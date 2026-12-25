#!/usr/bin/env Rscript
# Usage: Rscript fit_boys_mediation.R output_directory [replicates]
# Matched-pair bootstrap for an additive linear single-mediator analysis.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L) stop("Provide the model directory and optionally the number of draws")
workspace <- args[1L]
n_draws <- if (length(args) == 2L) as.integer(args[2L]) else 100000L
if (is.na(n_draws) || n_draws < 1000L) stop("At least 1,000 draws are required")
read_input <- function(file) read.delim(file.path(workspace, file), check.names = FALSE)
write_output <- function(value, name) {
  write.table(value, file.path(workspace, name), sep = "\t", row.names = FALSE,
              quote = FALSE, na = "", fileEncoding = "UTF-8")
}

boys <- read_input("boys_mediation_inputs.tsv")
stopifnot(nrow(boys) == 32L, sum(boys$gdm) == 17L,
          !anyNA(boys[, c("fasting", "mss", "mss_regional_z", "pair")]))
boys$mss_sd <- as.numeric(scale(boys$mss))
boys$regional_z_sd <- as.numeric(scale(boys$mss_regional_z))
model_covs <- c("maternal_age", "pre_bmi")

specifications <- list(
  unadjusted = list(covariates = character(), score = "mss_sd", bootstrap = "pair"),
  maternal = list(covariates = model_covs, score = "mss_sd", bootstrap = "pair"),
  maternal_pcs = list(covariates = c(model_covs, "pc1", "pc2"), score = "mss_sd", bootstrap = "pair"),
  regional_z = list(covariates = model_covs, score = "regional_z_sd", bootstrap = "pair"),
  individual = list(covariates = model_covs, score = "mss_sd", bootstrap = "boy")
)
metrics <- c("path_a", "path_b", "indirect", "direct", "total", "proportion")

get_design <- function(data, outcome, score, covariates) {
  x <- model.matrix(reformulate(c("fasting", covariates)), data)
  m <- data[[score]]
  list(x = x, x_with_m = cbind(x, mediator = m), m = m, y = data[[outcome]])
}

calculate <- function(rows, design) {
  simple_design <- design$x[rows, , drop = FALSE]
  mediator_fit <- lm.fit(simple_design, design$m[rows])
  total_fit <- lm.fit(simple_design, design$y[rows])
  outcome_design <- design$x_with_m[rows, , drop = FALSE]
  outcome_fit <- lm.fit(outcome_design, design$y[rows])
  if (mediator_fit$rank != ncol(simple_design) ||
      total_fit$rank != ncol(simple_design) ||
      outcome_fit$rank != ncol(outcome_design)) {
    return(setNames(rep(NA_real_, length(metrics)), metrics))
  }
  a <- unname(mediator_fit$coefficients["fasting"])
  b <- unname(outcome_fit$coefficients["mediator"])
  direct <- unname(outcome_fit$coefficients["fasting"])
  total <- unname(total_fit$coefficients["fasting"])
  indirect <- a * b
  if (abs(indirect + direct - total) > 1e-9 * max(1, abs(indirect), abs(direct), abs(total))) {
    stop("Direct plus indirect differs from the separately fitted total effect")
  }
  c(path_a = a, path_b = b, indirect = indirect, direct = direct, total = total,
    proportion = if (total == 0) NA_real_ else indirect / total)
}

make_draws <- function(units, draws, seed) {
  set.seed(seed)
  indices <- split(seq_along(units), units)
  replicate(draws, {
    resampled <- sample.int(length(indices), length(indices), replace = TRUE)
    unlist(indices[resampled], use.names = FALSE)
  }, simplify = FALSE)
}

verify_with_mediation <- function(data, outcome, spec, exact) {
  m_formula <- reformulate(c("fasting", spec$covariates), spec$score)
  y_formula <- reformulate(c("fasting", spec$score, spec$covariates), outcome)
  mf <- do.call("lm", list(formula = m_formula, data = data))
  yf <- do.call("lm", list(formula = y_formula, data = data))
  set.seed(10723L)
  # Independent implementation of the full-data estimates. Its auxiliary draws
  # are not used for the reported intervals, which use the original pairs.
  checked <- suppressMessages(mediation::mediate(
    mf, yf, treat = "fasting", mediator = spec$score,
    control.value = 4.5, treat.value = 5.5, boot = TRUE, sims = 50L,
    boot.ci.type = "perc"
  ))
  expected <- c(indirect = checked$d.avg, direct = checked$z.avg,
                total = checked$tau.coef, proportion = checked$n.avg)
  stopifnot(all(abs(exact[names(expected)] - expected) < 1e-9))
  data.frame(outcome = outcome, model = if (length(spec$covariates)) "maternal" else "unadjusted",
             max_abs_point_diff = max(abs(exact[names(expected)] - expected)))
}

all_estimates <- list()
diagnostics <- list()
mediation_check <- list()
for (outcome in c("bmi", "hdl")) {
  # Hold participants fixed between the unadjusted and adjusted comparisons.
  cases <- complete.cases(boys[, c(outcome, "fasting", "mss_sd", "regional_z_sd",
                                  model_covs, "pc1", "pc2", "pair")])
  participants <- boys[cases, , drop = FALSE]
  units <- table(participants$pair)
  pair_seed <- if (outcome == "bmi") 62081L else 62082L
  bootstrap_pairs <- make_draws(participants$pair, n_draws, pair_seed)
  bootstrap_boys <- make_draws(seq_len(nrow(participants)), n_draws, pair_seed + 100L)
  stopifnot(length(units) == 23L)
  for (model in names(specifications)) {
    spec <- specifications[[model]]
    design <- get_design(participants, outcome, spec$score, spec$covariates)
    exact <- calculate(seq_len(nrow(participants)), design)
    if (anyNA(exact)) stop("Unidentified full-data model")
    pair_sampling <- spec$bootstrap == "pair"
    samples <- if (pair_sampling) bootstrap_pairs else bootstrap_boys
    draws <- vapply(samples, calculate, FUN.VALUE = setNames(numeric(length(metrics)), metrics),
                    design = design)
    fit_n <- sum(is.finite(draws["total", ]))
    ratio_n <- sum(is.finite(draws["proportion", ]))
    if (fit_n < .99 * n_draws || ratio_n < .99 * n_draws) {
      stop("Fewer than 99% of draws yielded estimates")
    }
    ci <- vapply(seq_along(metrics), function(k) {
      valid <- draws[k, is.finite(draws[k, ])]
      quantile(valid, c(.025, .975), names = FALSE, type = 7L)
    }, FUN.VALUE = numeric(2L))
    all_estimates[[length(all_estimates) + 1L]] <- data.frame(
      outcome = outcome, model = model, bootstrap_unit = spec$bootstrap,
      metric = metrics, n = nrow(participants), estimate = unname(exact),
      lcl = ci[1L, ], ucl = ci[2L, ]
    )
    diagnostics[[length(diagnostics) + 1L]] <- data.frame(
      outcome = outcome, model = model, bootstrap_unit = spec$bootstrap,
      n = nrow(participants), n_gdm = sum(participants$gdm),
      n_control = sum(1 - participants$gdm), pair_clusters = length(units),
      pair_doubletons = sum(units == 2L), pair_singletons = sum(units == 1L),
      fasting_min = min(participants$fasting), fasting_max = max(participants$fasting),
      seed = if (pair_sampling) pair_seed else pair_seed + 100L,
      draws = n_draws, full_rank_draws = fit_n, defined_ratio_draws = ratio_n,
      opposite_total_sign = mean(draws["total", is.finite(draws["total", ])] * exact["total"] < 0),
      ratios_outside = mean(abs(draws["proportion", is.finite(draws["proportion", ])] - 0.5) > .5)
    )
    if (model %in% c("unadjusted", "maternal")) {
      mediation_check[[length(mediation_check) + 1L]] <-
        verify_with_mediation(participants, outcome, spec, exact)
    }
  }
}

results <- do.call(rbind, all_estimates)
flow <- do.call(rbind, diagnostics)
crosscheck <- do.call(rbind, mediation_check)
old <- results[results$model == "unadjusted" & results$metric == "proportion", ]
stopifnot(
  nrow(results) == 60L, nrow(flow) == 10L, nrow(crosscheck) == 4L,
  !anyDuplicated(results[, c("outcome", "model", "metric")]),
  identical(as.integer(old$n), c(31L, 32L)),
  identical(round(100 * old$estimate, 1), c(33.0, 40.7)),
  all(results$lcl < results$ucl)
)
write_output(results, "mediation_results.tsv")
write_output(flow, "bootstrap_diagnostics.tsv")
write_output(crosscheck, "mediation_package_check.tsv")
write_output(data.frame(r = R.version.string, mediation = as.character(packageVersion("mediation"))),
             "computation_environment.tsv")
print(results[results$metric %in% c("indirect", "direct", "total", "proportion"), ],
      row.names = FALSE, digits = 5)
cat("Verified decomposition at each draw, exact point estimates against mediation, and archived proportions.\n")