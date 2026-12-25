# Extract fixed Table 2 DMR methylation from the original cohort-specific BSseq archives.
# Usage: Rscript extract_dmr_methylation.R wgbs_directory audited_table2.xlsx output_directory
suppressPackageStartupMessages(library(bsseq))
options(stringsAsFactors = FALSE, digits = 16)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Supply the WGBS directory, audited Table 2 workbook and output directory.")
}
root <- args[1]
out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cohort_dirs <- c(Overall = "GDM_ALL", Boys = "GDM_Male", Girls = "GDM_Female")
cohort_n <- c(Overall = 60L, Boys = 32L, Girls = 28L)
cohort_regions <- c(Overall = 13L, Boys = 13L, Girls = 12L)
cn_groups <- setNames(names(cohort_dirs), c("\u5168\u4f53", "\u7537\u5b69", "\u5973\u5b69"))
clean_id <- function(x) trimws(as.character(x))

candidate_raw <- openxlsx::read.xlsx(args[2], sheet = "38\u4e2aDMR\u6838\u67e5",
    startRow = 7, cols = 2:8, check.names = FALSE)
expected_headers <- c("\u7ec4\u522b", "\u57fa\u56e0\u6ce8\u91ca", "\u67d3\u8272\u4f53",
    "DSS \u8d77\u70b9", "DSS \u7ec8\u70b9")
stopifnot(identical(names(candidate_raw)[1:5], gsub(" ", ".", expected_headers, fixed = TRUE)), ncol(candidate_raw) == 7L)
names(candidate_raw) <- c("group_zh", "symbol", "chr", "start", "end", "dss_delta_pp", "archived_cpgs")
candidate <- candidate_raw[candidate_raw$group_zh %in% names(cn_groups), , drop = FALSE]
candidate$group <- unname(cn_groups[candidate$group_zh])
candidate$symbol <- as.character(candidate$symbol)
candidate$chr <- as.character(candidate$chr)
for (field in c("start", "end", "archived_cpgs")) {
    candidate[[field]] <- as.integer(candidate[[field]])
}
candidate$dss_delta_pp <- as.numeric(candidate$dss_delta_pp)
candidate$key <- paste0(candidate$chr, ":", candidate$start, "-", candidate$end)
stopifnot(
    identical(as.integer(table(factor(candidate$group,levels=names(cohort_dirs)))),unname(cohort_regions)),
    !anyDuplicated(candidate$key), all(candidate$chr %in% paste0("chr", 1:22)),
    all(candidate$end >= candidate$start),
    all(candidate$archived_cpgs > 0L),
    all(is.finite(candidate$dss_delta_pp))
)

global <- openxlsx::read.xlsx(file.path(root, "GDM_ALL", "sample_info.xlsx"), check.names = FALSE)
global$Name <- clean_id(global$Name)
global$NO2 <- clean_id(global$NO2)
stopifnot(nrow(global) == 60L, !anyNA(global$Name), !anyNA(global$NO2),
    !anyDuplicated(global$Name), !anyDuplicated(global$NO2),
    all(global$Diagnosis %in% c("Control", "GDM")), all(global$Sex %in% c("M", "F")))

extract_group <- function(group) {
    source_dir <- file.path(root, cohort_dirs[[group]])
    region <- candidate[candidate$group == group, , drop = FALSE]
    intervals <- GenomicRanges::GRanges(
        region$chr, IRanges::IRanges(start = region$start, end = region$end)
    )
    message(group, ": loading its original BSseq object.")
    e <- new.env(parent = baseenv())
    if (!"bs.filtered" %in% load(file.path(source_dir, "RData", "bismark.RData"), envir = e)) {
        stop("No bs.filtered in ", source_dir)
    }
    object <- e$bs.filtered
    rm(e)
    stopifnot(inherits(object, "BSseq"), ncol(object) == cohort_n[[group]])
    ids <- clean_id(colnames(object))
    m <- as.data.frame(SummarizedExperiment::colData(object))
    gm <- match(ids, global$Name)
    stopifnot(!anyNA(gm), !anyDuplicated(gm),
        all(as.character(m$Diagnosis) == global$Diagnosis[gm]),
        all(as.character(m$Sex) == global$Sex[gm]),
        all(as.numeric(m$Age) == as.numeric(global$Age[gm])),
        all(is.finite(m$PC1)), all(is.finite(m$PC2)))
    local <- openxlsx::read.xlsx(file.path(source_dir,"sample_info.xlsx"),check.names=FALSE)
    lm <- match(ids,clean_id(local$Name))
    stopifnot(!anyNA(lm), !anyDuplicated(lm),
        all(clean_id(local$NO2[lm]) == global$NO2[gm]),
        all(local$Diagnosis[lm] == global$Diagnosis[gm]),
        all(local$Sex[lm] == global$Sex[gm]),
        max(abs(local$PC1[lm] - m$PC1)) < 1e-10,
        max(abs(local$PC2[lm] - m$PC2)) < 1e-10)
    if (group == "Boys") stopifnot(all(m$Sex == "M"))
    if (group == "Girls") stopifnot(all(m$Sex == "F"))

    hits <- GenomicRanges::findOverlaps(intervals, GenomicRanges::granges(object), ignore.strand = TRUE)
    subject_rows <- S4Vectors::subjectHits(hits)
    region_i <- S4Vectors::queryHits(hits)
    use_rows <- sort(unique(subject_rows))
    selected <- object[use_rows, ]
    M <- as.matrix(bsseq::getCoverage(selected, type = "M", withDimnames = FALSE))
    N <- as.matrix(bsseq::getCoverage(selected, type = "Cov", withDimnames = FALSE))
    rm(object, selected)
    invisible(gc())
    stopifnot(identical(dim(M),dim(N)), ncol(M) == nrow(m), all(M >= 0 & M <= N))
    beta <- M / N
    beta[N == 0L] <- NA_real_
    index <- split(match(subject_rows, use_rows), factor(region_i, levels = seq_len(nrow(region))))
    stopifnot(identical(as.integer(lengths(index)), region$archived_cpgs))
    exposed <- m$Diagnosis == "GDM"
    means <- vapply(index, function(i) colMeans(beta[i, , drop = FALSE], na.rm = TRUE) * 100,
        numeric(nrow(m)))
    colnames(means) <- region$key
    raw_delta <- vapply(index, function(i) 100 * (
        mean(beta[i, exposed, drop = FALSE], na.rm = TRUE) -
        mean(beta[i, !exposed, drop = FALSE], na.rm = TRUE)), numeric(1))
    stopifnot(all(is.finite(means)), all(means >= 0 & means <= 100),
        max(abs(raw_delta - region$dss_delta_pp)) < 1e-8)
    audit <- data.frame(
        group = group, symbol = region$symbol, key = region$key, cpgs = lengths(index),
        min_covered_cpgs = vapply(index, function(i) min(colSums(N[i, , drop = FALSE] > 0L)), numeric(1)),
        archived_delta_pp = region$dss_delta_pp, reproduced_delta_pp = raw_delta,
        absolute_delta_difference_pp = abs(raw_delta - region$dss_delta_pp))
    message(group, ": ", nrow(region), " regions checked against archive.")
    list(region = region,
         metadata = data.frame(NO2 = global$NO2[gm], male = as.integer(m$Sex == "M"),
             gdm = as.integer(exposed), age_years = as.numeric(m$Age), PC1 = m$PC1, PC2 = m$PC2),
         mean_pp = means, audit = audit)
}

output <- setNames(vector("list",length(cohort_dirs)),names(cohort_dirs))
for (group in names(output)) {
    output[[group]] <- extract_group(group)
    invisible(gc())
}
combined <- rbind(output$Boys$metadata[,"NO2",drop=FALSE], output$Girls$metadata[,"NO2",drop=FALSE])
stopifnot(setequal(combined$NO2, output$Overall$metadata$NO2), nrow(combined) == 60L,
    !anyDuplicated(combined$NO2))
saveRDS(output, file.path(out,"dmr_inputs.rds"))
write.table(do.call(rbind,lapply(output, `[[`, "audit")), file.path(out,"extraction_check.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
message("Verified all 38 coordinates, CpG counts and archived raw methylation differences.")

