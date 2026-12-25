#!/usr/bin/env Rscript
# Fit the MSS phenotype comparisons and check exact agreement with the archived analysis.
suppressPackageStartupMessages(library(clubSandwich))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the directory prepared by prepare_mss_data.py")
folder <- args[1L]

read_results <- function(name) {
  read.delim(file.path(folder, name), encoding = "UTF-8", check.names = FALSE)
}
write_results <- function(data, name) {
  write.table(data, file.path(folder, name), sep = "\t", row.names = FALSE,
              quote = FALSE, na = "", fileEncoding = "UTF-8")
}

source_data <- read_results("model_inputs.tsv")
old <- read_results("archived_results.tsv")
traits <- read_results("traits.tsv")$trait
score_audit <- read_results("score_audit.tsv")
if (any(score_audit$signed_raw_max_difference > 1e-10)) {
  stop("The signed mean of the raw DMR proportions failed to reproduce the archived score")
}

specifications <- data.frame(
  specification = c("archived", "regional_z_pc", "archived_no_pc", "as_written"),
  score_field = c("archived_mss", "manuscript_mss", "archived_mss", "manuscript_mss"),
  include_pc = c(TRUE, TRUE, FALSE, FALSE)
)

add_controls <- function(stratum, pc, added_gdm) {
  c("maternal_age", "pre_bmi", if (stratum == "overall") "male",
    if (pc) c("pc1", "pc2"), if (added_gdm) "gdm")
}

get_sample <- function(data, traits, controls) {
  kept <- complete.cases(data[, unique(c(traits, "score", "pair", "gdm", controls))])
  complete <- data[kept, , drop = FALSE]
  if (!all(0:1 %in% complete$gdm)) stop("Both GDM groups are required in each trait comparison")
  complete
}

fit_model <- function(data, controls, pair_inference) {
  fit <- lm(reformulate(c("score", controls), "outcome"), data = data, na.action = na.fail)
  if (fit$rank != length(coef(fit))) stop("Rank-deficient MSS model")
  est <- coef(summary(fit))["score", ]
  ci <- confint(fit, "score")[1L, ]
  ordinary <- c(beta = unname(est[1L]), se = unname(est[2L]),
                lcl = unname(ci[1L]), ucl = unname(ci[2L]), p = unname(est[4L]))
  clustered <- c(pair_se = NA_real_, pair_df = NA_real_, pair_lcl = NA_real_,
                 pair_ucl = NA_real_, pair_p = NA_real_)
  if (pair_inference) {
    cr2 <- vcovCR(fit, cluster = data$pair, type = "CR2")
    test <- coef_test(fit, vcov = cr2, test = "Satterthwaite", coefs = "score")
    limit <- qt(.975, df = test$df_Satt)
    clustered <- c(pair_se = test$SE, pair_df = test$df_Satt,
                   pair_lcl = ordinary[["beta"]] - limit * test$SE,
                   pair_ucl = ordinary[["beta"]] + limit * test$SE,
                   pair_p = test$p_Satt)
  }
  c(ordinary, clustered)
}

report_counts <- function(data) {
  c(n = nrow(data), n_gdm = sum(data$gdm), n_control = sum(1 - data$gdm),
    pair_clusters = length(unique(data$pair)))
}

analyses <- list()
lipid_check <- list()
lipid_stats <- list()

for (stratum in c("overall", "boys", "girls")) {
  group <- source_data[source_data$stratum == stratum, , drop = FALSE]
  for (i in seq_len(nrow(specifications))) {
    spec <- specifications[i, ]
    group$score <- as.numeric(scale(group[[spec$score_field]]))
    score_sd <- sd(group[[spec$score_field]])
    full_controls <- add_controls(stratum, spec$include_pc, TRUE)
    for (trait in traits) {
      sample <- get_sample(group, trait, full_controls)
      outcome_sd <- sd(group[[trait]], na.rm = TRUE)
      if (!is.finite(outcome_sd) || outcome_sd <= 0) stop("Outcome has no variance: ", trait)
      sample$outcome <- (sample[[trait]] - mean(group[[trait]], na.rm = TRUE)) / outcome_sd
      for (added_gdm in c(FALSE, TRUE)) {
        controls <- add_controls(stratum, spec$include_pc, added_gdm)
        m <- fit_model(sample, controls, pair_inference = (spec$specification == "archived"))
        analyses[[length(analyses) + 1L]] <- data.frame(
          stratum = stratum, trait = trait, specification = spec$specification,
          added_gdm = as.integer(added_gdm),
          as.list(report_counts(sample)), score_sd = score_sd, outcome_sd = outcome_sd,
          as.list(m),
          beta_raw_outcome = m[["beta"]] * outcome_sd,
          lcl_raw_outcome = m[["lcl"]] * outcome_sd,
          ucl_raw_outcome = m[["ucl"]] * outcome_sd
        )
      }
    }
  }

  group$score <- as.numeric(scale(group$archived_mss))
  lipid_traits <- c("tc", "hdl", "non_hdl")
  lipid_sample <- get_sample(group, lipid_traits, add_controls(stratum, TRUE, TRUE))
  for (exposure in 0:1) {
    valid <- lipid_sample$non_hdl[lipid_sample$gdm == exposure]
    lipid_stats[[length(lipid_stats) + 1L]] <- data.frame(
      stratum = stratum, gdm = exposure, n = length(valid),
      mean = mean(valid), sd = sd(valid)
    )
  }
  for (added_gdm in c(FALSE, TRUE)) {
    betas <- numeric()
    for (trait in lipid_traits) {
      lipid_sample$outcome <- lipid_sample[[trait]]
      m <- fit_model(lipid_sample, add_controls(stratum, TRUE, added_gdm), pair_inference = TRUE)
      betas[trait] <- m[["beta"]]
      lipid_check[[length(lipid_check) + 1L]] <- data.frame(
        stratum = stratum, trait = trait, added_gdm = as.integer(added_gdm),
        as.list(report_counts(lipid_sample)), as.list(m)
      )
    }
    if (abs(betas[["tc"]] - betas[["hdl"]] - betas[["non_hdl"]]) > 1e-12) {
      stop("Coefficients do not agree with the TC = HDL-C + non-HDL-C identity")
    }
  }
}

fit <- do.call(rbind, analyses)
fit$q22 <- fit$q23 <- fit$pair_q22 <- fit$pair_q23 <- NA_real_
families <- split(seq_len(nrow(fit)), list(fit$stratum, fit$specification, fit$added_gdm))
for (index in families) {
  original <- index[fit$trait[index] != "non_hdl"]
  if (length(index) != 23L || length(original) != 22L) stop("Invalid multiplicity family")
  fit$q22[original] <- p.adjust(fit$p[original], "BH")
  fit$q23[index] <- p.adjust(fit$p[index], "BH")
  if (all(is.finite(fit$pair_p[index]))) {
    fit$pair_q22[original] <- p.adjust(fit$pair_p[original], "BH")
    fit$pair_q23[index] <- p.adjust(fit$pair_p[index], "BH")
  }
}

archive_base <- fit[
  fit$specification == "archived" & fit$added_gdm == 0L & fit$trait != "non_hdl", ]
audit <- merge(old, archive_base, by = c("stratum", "trait"), sort = FALSE)
audit$recreated_beta <- audit$beta / audit$score_sd
audit$recreated_lcl <- audit$lcl / audit$score_sd
audit$recreated_ucl <- audit$ucl / audit$score_sd
audit$recreated_p <- audit$p
audit$recreated_q <- audit$q22
checks <- c("beta", "lcl", "ucl", "p", "q")
for (field in checks) {
  audit[[paste0("abs_diff_", field)]] <- abs(audit[[paste0("archive_", field)]] -
                                             audit[[paste0("recreated_", field)]])
}
stopifnot(
  nrow(audit) == 66L, sum(audit$figure_4a) == 30L,
  nrow(fit) == 552L, !anyDuplicated(fit[, c("stratum", "trait", "specification", "added_gdm")]),
  all(as.matrix(audit[, paste0("abs_diff_", checks)]) < 1e-8),
  all(fit$lcl <= fit$beta & fit$beta <= fit$ucl),
  all(fit$q23 >= fit$p),
  all(fit$pair_df[fit$specification == "archived"] > 0)
)
wide_names <- c("stratum", "trait", "specification", "n", "n_gdm", "n_control", "pair_clusters")
comparison <- merge(fit[fit$added_gdm == 0L, ], fit[fit$added_gdm == 1L, ],
                    by = wide_names, suffixes = c("_base", "_gdm"), sort = FALSE)
stopifnot(nrow(comparison) == 276L)
comparison$delta_beta <- comparison$beta_gdm - comparison$beta_base
comparison$direction_same <- sign(comparison$beta_gdm) == sign(comparison$beta_base)

write_results(fit, "mss_models.tsv")
write_results(comparison, "mss_comparisons.tsv")
write_results(audit[, c("stratum", "trait", "n", "figure_4a", paste0("archive_", checks),
                       paste0("recreated_", checks), paste0("abs_diff_", checks))],
              "baseline_audit.tsv")
write_results(do.call(rbind, lipid_check), "lipid_components.tsv")
write_results(do.call(rbind, lipid_stats), "non_hdl_descriptives.tsv")

key <- comparison[comparison$specification %in% c("archived", "as_written") &
                    comparison$trait %in% c("bmi", "bf", "tc", "hdl", "non_hdl"), ]
print(key[, c("stratum", "trait", "specification", "n", "beta_base", "p_base", "q22_base",
              "beta_gdm", "lcl_gdm", "ucl_gdm", "p_gdm", "q23_gdm", "pair_p_gdm", "pair_q23_gdm")],
      row.names = FALSE, digits = 4)
cat(sprintf("Verified %d archived fits, %d new fits and the common-sample lipid identity.\n",
            nrow(audit), nrow(fit)))