# Regional sensitivity estimates in the 38 fixed DMRs from Table 2.
# Usage: Rscript fit_dmr_sensitivity.R dmr_inputs.rds clinical.xlsx matching.csv output_directory
suppressPackageStartupMessages(library(clubSandwich))
options(stringsAsFactors = FALSE, digits = 16)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
    stop("Supply region inputs, the clinical workbook, the original pair CSV and an output directory.")
}
region_data <- readRDS(args[1])
clinical <- openxlsx::read.xlsx(args[2], check.names = FALSE)
names(clinical) <- enc2utf8(names(clinical))
match_table <- read.csv(args[3], skip = 1L, header = FALSE, check.names = FALSE,
    col.names = c("row","NO2","gdm","maternal_age","pre_bmi","sex","age_years",
                  "match_stratum","distance","subclass"),
    colClasses = "character")
out <- args[4]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

clean_id <- function(x) trimws(as.character(x))
numeric_column <- function(x, label) {
    if (is.null(x)) stop("Missing field ", label)
    v <- trimws(as.character(x))
    missing <- is.na(v) | tolower(v) %in% c("", "--", "na", "n/a", "nan", "null")
    v[missing] <- NA_character_
    ans <- suppressWarnings(as.numeric(v))
    if (any(!is.finite(ans) & !missing)) stop("Invalid numeric values in ", label)
    ans
}
write_summary <- function(data, name) {
    write.table(data, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE,
        na = "", fileEncoding = "UTF-8")
}

clinical$NO2 <- clean_id(clinical$NO2)
match_table$NO2 <- clean_id(match_table$NO2)
stopifnot(nrow(clinical) == 60L, nrow(match_table) == 60L,
    !anyNA(clinical$NO2), !anyDuplicated(clinical$NO2), !anyNA(match_table$NO2),
    !anyDuplicated(match_table$NO2), setequal(clinical$NO2, match_table$NO2))
match_table <- match_table[match(clinical$NO2, match_table$NO2), , drop = FALSE]
groups <- names(region_data)
gdm <- numeric_column(clinical$diabetes, "diabetes")
sex <- numeric_column(clinical$sex1, "sex1")
age <- numeric_column(match_table$age_years, "matched participant age")
delivery <- numeric_column(clinical$delive, "delivery")
weight_gain <- numeric_column(clinical$PWEIGAIN, "gestational weight gain")
body_fat <- numeric_column(clinical[["\u4f53\u8102\u767e\u5206\u6bd4"]], "body fat percentage")
height_cm <- numeric_column(clinical[["\u8eab\u9ad8"]], "height")
weight_kg <- numeric_column(clinical[["\u4f53\u91cd"]], "weight")
bmi <- weight_kg / (height_cm / 100)^2
pair <- paste(match_table$match_stratum, match_table$subclass, sep = "_")
stopifnot(
    all(gdm %in% 0:1), all(gdm == numeric_column(match_table$gdm, "matched GDM labels")),
    all(sex %in% 1:2), all(is.finite(age)),
    all(delivery %in% 0:1), all(is.finite(weight_gain)),
    all(height_cm[!is.na(height_cm)] > 0), all(weight_kg[!is.na(weight_kg)] > 0),
    all(body_fat[!is.na(body_fat)] >= 0 & body_fat[!is.na(body_fat)] <= 100),
    all(bmi[!is.na(bmi)] > 0), all(table(pair) == 2L), length(unique(pair)) == 30L,
    all(tapply(gdm, pair, sum) == 1L)
)
inputs <- data.frame(NO2 = clinical$NO2, male = as.integer(sex == 1L), gdm = gdm,
    age_years = age, pair = pair, delivery = delivery, weight_gain = weight_gain,
    body_fat = body_fat, bmi = bmi)
scenarios <- data.frame(
    term = c("delivery","weight_gain","body_fat","bmi"),
    label = c("Caesarean delivery", "Gestational weight gain", "Body fat percentage", "Same-visit BMI"),
    common_age_term = c(FALSE,FALSE,TRUE,TRUE)
)

match_model_data <- function(g) {
    methyl <- region_data[[g]]$metadata
    i <- match(methyl$NO2, inputs$NO2)
    stopifnot(!anyNA(i), !anyDuplicated(i))
    data <- inputs[i, , drop = FALSE]
    stopifnot(data$male == methyl$male, data$gdm == methyl$gdm, data$age_years == methyl$age_years)
    data$PC1 <- methyl$PC1
    data$PC2 <- methyl$PC2
    data
}
model_data <- setNames(lapply(groups, match_model_data),groups)

fit_gdm <- function(data, covariates) {
    fit <- lm(reformulate(c("gdm", covariates), "methylation_pp"), data = data, na.action = na.fail)
    if (fit$rank != length(coef(fit))) stop("Rank-deficient regional regression.")
    robust <- vcovCR(fit, cluster = data$pair, type = "CR2")
    estimate <- coef_test(fit, vcov = robust, coefs = "gdm", test = "Satterthwaite", p_values = TRUE)
    beta <- unname(estimate$beta)
    se <- unname(estimate$SE)
    df <- unname(estimate$df_Satt)
    p <- unname(estimate$p_Satt)
    left <- beta - qt(.975, df) * se
    right <- beta + qt(.975, df) * se
    stopifnot(length(beta) == 1L, is.finite(beta), se > 0, df > 0, is.finite(p), 0 <= p, p <= 1,
        abs(beta - coef(fit)[["gdm"]]) < 1e-12,
        abs(se - sqrt(robust["gdm","gdm"])) < 1e-12,
        abs(p - 2*pt(-abs(beta/se), df)) < 1e-12)
    c(beta_pp = beta, ci_low_pp = left, ci_high_pp = right, se_pp = se, df = df, p = p)
}

results <- list()
flow <- list()
for (g in groups) {
    design <- model_data[[g]]
    region <- region_data[[g]]$region
    methylation <- region_data[[g]]$mean_pp
    for (s in seq_len(nrow(scenarios))) {
        term <- scenarios$term[s]
        base_terms <- c("PC1","PC2", if (g == "Overall") "male",
            if (scenarios$common_age_term[s]) "age_years")
        keep <- complete.cases(design[, c("gdm", "pair", base_terms, term), drop = FALSE])
        n_eligible <- sum(keep)
        d <- design[keep, , drop = FALSE]
        n_cases <- sum(d$gdm == 1L)
        n_control <- sum(d$gdm == 0L)
        n_clusters <- length(unique(d$pair))
        n_intact <- sum(table(d$pair) == 2L)
        stopifnot(n_eligible == n_cases+n_control, n_eligible == n_clusters+n_intact)
        flow[[length(flow)+1L]] <- data.frame(
            group = g, term = term, n_total = nrow(design), n = n_eligible,
            n_gdm = n_cases, n_control = n_control, original_pairs_represented = n_clusters,
            complete_pairs = n_intact,
            missing_gdm = sum(!keep & design$gdm == 1L),
            missing_control = sum(!keep & design$gdm == 0L),
            x_mean = mean(d[[term]]), x_sd = sd(d[[term]]), x_min = min(d[[term]]), x_max = max(d[[term]]))
        for (i in seq_len(nrow(region))) {
            d$methylation_pp <- methylation[keep, i]
            stopifnot(all(is.finite(d$methylation_pp)), identical(colnames(methylation)[i], region$key[i]))
            before <- fit_gdm(d, base_terms)
            after <- fit_gdm(d, c(base_terms, term))
            results[[length(results)+1L]] <- data.frame(
                group = g, term = term, symbol = region$symbol[i], key = region$key[i],
                chr = region$chr[i], start = region$start[i], end = region$end[i],
                n = n_eligible, n_gdm = n_cases, n_control = n_control,
                pair_clusters = n_clusters, complete_pairs = n_intact,
                as.list(setNames(before,paste0("base_",names(before)))),
                as.list(setNames(after,paste0("adjusted_",names(after)))),
                change_pp = unname(after["beta_pp"] - before["beta_pp"]),
                absolute_change_pp = unname(abs(after["beta_pp"] - before["beta_pp"])),
                magnitude_change_pp = unname(abs(after["beta_pp"]) - abs(before["beta_pp"])),
                same_direction = unname(sign(after["beta_pp"]) == sign(before["beta_pp"])))
        }
    }
}
result <- do.call(rbind,results)
flow <- do.call(rbind,flow)
stopifnot(nrow(result) == 38L * nrow(scenarios), all(table(result$term)==38L),
          nrow(flow) == length(groups)*nrow(scenarios))

result$base_q <- result$adjusted_q <- NA_real_
for (term in scenarios$term) {
    here <- result$term == term
    result$base_q[here] <- p.adjust(result$base_p[here], method = "BH")
    result$adjusted_q[here] <- p.adjust(result$adjusted_p[here], method = "BH")
}
stopifnot(all(is.finite(result$base_q)), all(is.finite(result$adjusted_q)),
    all(result$base_p <= result$base_q + 1e-12), all(result$adjusted_p <= result$adjusted_q + 1e-12))

summaries <- list()
for (term in scenarios$term) {
    for (g in c("All regions", groups)) {
        x <- result[result$term == term & if (g=="All regions") TRUE else result$group == g, , drop=FALSE]
        max_i <- which.max(x$absolute_change_pp)
        base_pass <- x$base_q < .05
        adjusted_pass <- x$adjusted_q < .05
        summaries[[length(summaries)+1L]] <- data.frame(
            term=term, group=g, n_regions=nrow(x), same_direction=sum(x$same_direction),
            median_absolute_change_pp=median(x$absolute_change_pp),
            median_magnitude_change_pp=median(x$magnitude_change_pp),
            largest_change_pp=x$absolute_change_pp[max_i],
            largest_change_group=x$group[max_i], largest_change_gene=x$symbol[max_i],
            largest_change_key=x$key[max_i], n_nominal_base=sum(x$base_p<.05),
            n_nominal_adjusted=sum(x$adjusted_p<.05),
            n_bh_base=sum(base_pass), n_bh_adjusted=sum(adjusted_pass),
            n_bh_both=sum(base_pass&adjusted_pass),
            lost_q=sum(base_pass&!adjusted_pass), gained_q=sum(!base_pass&adjusted_pass))
    }
}
summary <- do.call(rbind,summaries)
write_summary(result,"sensitivity_details.tsv")
write_summary(flow,"sample_flow.tsv")
write_summary(summary,"sensitivity_summary.tsv")
write_summary(data.frame(scenarios),"scenarios.tsv")
print(summary[summary$group=="All regions", ],row.names=FALSE,digits=5)

