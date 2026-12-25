
# Refit exposure-by-sex interactions for the candidate regions in Table 2.
# Arguments: bismark.RData, sample_info.xlsx, candidate_DMRs_hg38.csv,
# DMR_mean_all.xlsx (extraction check), and output folder.
# The output files contain region-level summaries only.
suppressPackageStartupMessages(library(bsseq))
options(stringsAsFactors = FALSE, digits = 16)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Supply the BSseq file, sample workbook, candidate CSV, historical DMR means, and output folder.")
}
names(args) <- c("bsseq", "sample_info", "candidates", "historical", "output")
dir.create(args[["output"]], recursive = TRUE, showWarnings = FALSE)

save_table <- function(table, name) {
  write.table(
    table, file.path(args[["output"]], name), sep = "\t", row.names = FALSE,
    quote = FALSE, na = "", fileEncoding = "UTF-8"
  )
}

candidate <- read.csv(args[["candidates"]], fileEncoding = "UTF-8-BOM")
candidate_counts <- table(factor(candidate$analysis_set, levels = c("Overall", "Boys", "Girls")))
region_key <- paste(candidate$chr, candidate$start, candidate$end, sep = ":")
stopifnot(
  nrow(candidate) == 38L,
  identical(as.integer(candidate_counts), c(13L, 13L, 12L)),
  !anyNA(candidate[c("analysis_set", "dmr_id", "chr", "start", "end", "symbol")]),
  !anyDuplicated(candidate$dmr_id),
  !anyDuplicated(region_key),
  all(candidate$chr %in% paste0("chr", 1:22)),
  all(candidate$start > 0L),
  all(candidate$end - candidate$start + 1L == candidate$width)
)
regions <- GenomicRanges::GRanges(
  candidate$chr,
  IRanges::IRanges(start = candidate$start, end = candidate$end)
)
message("Validated the 38 candidate intervals. Loading the 60-sample WGBS object.")

data_env <- new.env(parent = baseenv())
if (!"bs.filtered" %in% load(args[["bsseq"]], envir = data_env)) {
  stop("The saved file does not contain bs.filtered.")
}
wgb <- data_env$bs.filtered
rm(data_env)
stopifnot(inherits(wgb, "BSseq"), ncol(wgb) == 60L)

sample_data <- as.data.frame(SummarizedExperiment::colData(wgb))
sample_info <- openxlsx::read.xlsx(args[["sample_info"]], sheet = 1L, check.names = FALSE)
sample_ids <- colnames(wgb)
sample_index <- match(sample_ids, sample_info$Name)
stopifnot(
  !anyDuplicated(sample_ids),
  !anyDuplicated(sample_info$Name),
  !anyNA(sample_index),
  nrow(sample_info) == length(sample_ids)
)
sample_info <- sample_info[sample_index, ]
stopifnot(
  !anyNA(sample_info$NO2),
  !anyDuplicated(sample_info$NO2),
  all(as.character(sample_data$Diagnosis) == as.character(sample_info$Diagnosis)),
  all(as.character(sample_data$Sex) == as.character(sample_info$Sex)),
  isTRUE(all.equal(as.numeric(sample_data$PC1), as.numeric(sample_info$PC1), tolerance = 1e-10)),
  isTRUE(all.equal(as.numeric(sample_data$PC2), as.numeric(sample_info$PC2), tolerance = 1e-10)),
  all(is.finite(sample_data$PC1)),
  all(is.finite(sample_data$PC2))
)

design <- data.frame(
  gdm = as.integer(sample_data$Diagnosis == "GDM"),
  male = as.integer(sample_data$Sex == "M"),
  PC1 = sample_data$PC1,
  PC2 = sample_data$PC2
)
stopifnot(
  sum(design$gdm == 0L & design$male == 0L) == 15L,
  sum(design$gdm == 1L & design$male == 0L) == 13L,
  sum(design$gdm == 0L & design$male == 1L) == 15L,
  sum(design$gdm == 1L & design$male == 1L) == 17L
)
saved_cpg_count <- nrow(wgb)
message("Verified 60 matched sample records. Extracting CpG counts within the fixed intervals.")

cpg_hits <- GenomicRanges::findOverlaps(regions, GenomicRanges::granges(wgb), ignore.strand = TRUE)
region_hits <- S4Vectors::queryHits(cpg_hits)
cpg_hits <- S4Vectors::subjectHits(cpg_hits)
keep_cpg <- sort(unique(cpg_hits))
stopifnot(length(keep_cpg) > 0L)
wgb_subset <- wgb[keep_cpg, ]
meth <- as.matrix(bsseq::getCoverage(wgb_subset, type = "M"))
cov <- as.matrix(bsseq::getCoverage(wgb_subset, type = "Cov"))
rm(wgb, wgb_subset)
invisible(gc())
stopifnot(
  identical(dim(meth), dim(cov)),
  ncol(meth) == nrow(design),
  !anyNA(meth),
  !anyNA(cov),
  all(meth >= 0 & meth <= cov)
)
beta <- meth / cov
beta[cov == 0L] <- NA_real_
indices <- split(match(cpg_hits, keep_cpg), factor(region_hits, levels = seq_len(nrow(candidate))))
stopifnot(all(lengths(indices) > 0L))

# Average covered CpG proportions with equal site weights, following the existing analysis code.
means <- vapply(indices, function(i) colMeans(beta[i, , drop = FALSE], na.rm = TRUE), numeric(ncol(beta)))
n_covered <- vapply(indices, function(i) colSums(cov[i, , drop = FALSE] > 0L), numeric(ncol(cov)))
colnames(means) <- candidate$dmr_id
stopifnot(all(means[is.finite(means)] >= 0 & means[is.finite(means)] <= 1))

# Validate extraction against the existing full-cohort DMR means, aligned by cohort number.
historical <- openxlsx::read.xlsx(args[["historical"]], sheet = 1L, check.names = FALSE)
historical_i <- match(as.character(sample_info$NO2), as.character(historical$NO2))
overall_rows <- which(candidate$analysis_set == "Overall")
overall_keys <- paste(candidate$chr[overall_rows], candidate$start[overall_rows], sep = "_")
stopifnot(
  !anyNA(historical_i), !anyDuplicated(historical$NO2),
  all(overall_keys %in% names(historical))
)
historical_means <- as.matrix(historical[historical_i, overall_keys, drop = FALSE])
stopifnot(is.numeric(historical_means))
check_means <- means[, overall_rows, drop = FALSE]
comparison_ok <- is.finite(historical_means) & is.finite(check_means)
delta <- abs(historical_means - check_means)
check <- data.frame(
  dmr_id = candidate$dmr_id[overall_rows],
  symbol = candidate$symbol[overall_rows],
  region = paste0(candidate$chr[overall_rows], ":", candidate$start[overall_rows], "-", candidate$end[overall_rows]),
  comparable_n = colSums(comparison_ok),
  n_equal_at_1e_8 = colSums(comparison_ok & delta <= 1e-8),
  max_abs_difference_pp = apply(delta, 2, max, na.rm = TRUE) * 100,
  pearson_r = vapply(seq_along(overall_rows), function(i) {
    cor(historical_means[, i], check_means[, i], use = "complete.obs")
  }, numeric(1))
)
message(sprintf(
  "Checked historical region means: %d of %d comparable values within 1e-8 (fraction units).",
  sum(check$n_equal_at_1e_8), sum(check$comparable_n)
))
message("Fitting exposure-by-sex models for the 38 candidate regions.")

contrast_result <- function(model, vector) {
  coefs <- coef(model)
  weights <- setNames(rep(0, length(coefs)), names(coefs))
  weights[names(vector)] <- vector
  estimate <- as.numeric(crossprod(weights, coefs))
  se <- sqrt(drop(crossprod(weights, vcov(model) %*% weights)))
  if (!is.finite(se) || se <= 0) stop("A model contrast has no estimable standard error.")
  df <- df.residual(model)
  margin <- qt(0.975, df = df) * se
  c(beta = estimate, lo = estimate - margin, hi = estimate + margin, p = 2 * pt(-abs(estimate / se), df))
}

analyze_region <- function(i) {
  d <- design
  d$methylation_pp <- means[, i] * 100
  d <- d[is.finite(d$methylation_pp), , drop = FALSE]
  cell_n <- c(
    girls_control_n = sum(d$male == 0L & d$gdm == 0L),
    girls_gdm_n = sum(d$male == 0L & d$gdm == 1L),
    boys_control_n = sum(d$male == 1L & d$gdm == 0L),
    boys_gdm_n = sum(d$male == 1L & d$gdm == 1L)
  )
  if (any(cell_n < 2L)) stop("Too few observations in a sex/exposure group for ", candidate$dmr_id[i])
  fit <- lm(methylation_pp ~ gdm * male + PC1 + PC2, data = d)
  if (fit$rank != 6L) stop("Rank-deficient model for ", candidate$dmr_id[i])
  girls <- contrast_result(fit, c(gdm = 1))
  boys <- contrast_result(fit, c(gdm = 1, "gdm:male" = 1))
  interaction <- contrast_result(fit, c("gdm:male" = 1))

  # Independent parameterizations verify both the male contrast and the interaction p-value.
  refit <- lm(methylation_pp ~ gdm * I(1 - male) + PC1 + PC2, data = d)
  boys_releveled <- contrast_result(refit, c(gdm = 1))
  reduced <- lm(methylation_pp ~ gdm + male + PC1 + PC2, data = d)
  nested_p <- anova(reduced, fit)[2, "Pr(>F)"]
  stopifnot(
    isTRUE(all.equal(boys, boys_releveled, tolerance = 1e-10)),
    isTRUE(all.equal(as.numeric(interaction["p"]), nested_p, tolerance = 1e-10)),
    isTRUE(all.equal(as.numeric(interaction["beta"]), as.numeric(boys["beta"] - girls["beta"]), tolerance = 1e-10))
  )
  as.list(c(
    n = nrow(d), cell_n,
    cpg_count = length(indices[[i]]), min_covered_cpg = min(n_covered[, i]),
    setNames(boys, paste0("boys_", names(boys))),
    setNames(girls, paste0("girls_", names(girls))),
    setNames(interaction, paste0("interaction_", names(interaction)))
  ))
}

models <- do.call(rbind, lapply(seq_len(nrow(candidate)), function(i) as.data.frame(analyze_region(i))))
results <- cbind(candidate, models)
results$interaction_fdr <- p.adjust(results$interaction_p, method = "BH", n = nrow(candidate))
results$direction <- paste0(
  ifelse(results$boys_beta > 0, "+", ifelse(results$boys_beta < 0, "-", "0")),
  ifelse(results$girls_beta > 0, "+", ifelse(results$girls_beta < 0, "-", "0"))
)
overlaps <- GenomicRanges::findOverlaps(regions, regions, ignore.strand = TRUE)
oi <- S4Vectors::queryHits(overlaps)
oj <- S4Vectors::subjectHits(overlaps)
results$overlapping_candidates <- vapply(seq_len(nrow(candidate)), function(i) {
  paste(candidate$dmr_id[oj[oi == i & oj != i]], collapse = ", ")
}, character(1))
stopifnot(all(is.finite(results$interaction_fdr)), all(results$interaction_fdr >= results$interaction_p - 1e-12))

# This smaller-family calculation is for reconciliation with the earlier 13-region report.
check$interaction_p <- results$interaction_p[overall_rows]
check$interaction_fdr_original_13 <- p.adjust(check$interaction_p, method = "BH")
directions <- as.data.frame(table(
  factor(results$analysis_set, levels = c("Overall", "Boys", "Girls")),
  factor(results$direction, levels = c("++", "+-", "-+", "--", "00", "0+", "0-", "+0", "-0"))
))
names(directions) <- c("analysis_set", "direction", "count")

save_table(results, "interaction_results.tsv")
save_table(check, "extraction_check.tsv")
save_table(directions, "direction_counts.tsv")
save_table(
  data.frame(
    sample_n = nrow(design), source_cpgs = saved_cpg_count, candidate_cpgs = length(keep_cpg),
    R_version = R.version.string, bsseq_version = as.character(packageVersion("bsseq"))
  ),
  "run_info.tsv"
)
message(sprintf("Finished %d interaction tests. FDR < 0.05 in %d regions.", nrow(results), sum(results$interaction_fdr < 0.05)))
print(results[order(results$interaction_p), c(
  "dmr_id", "symbol", "cpg_count", "n", "boys_beta", "girls_beta", "interaction_p", "interaction_fdr"
)], row.names = FALSE, digits = 7)

