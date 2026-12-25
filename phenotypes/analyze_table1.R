
# Reproduce revised Table 1 and sex-adjusted comparisons of 11 age-six traits
# for the original matched cohort. All exported results are aggregate statistics
# or Excel row references. No participant identifier is written.
#
# Usage: Rscript analyze_table1.R clinical.xlsx matched.csv sample_info.xlsx output_directory
# The matching CSV is read in its original ten-column order. This also supports
# exports with a local encoding in the header.

options(stringsAsFactors = FALSE, digits = 16)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Supply the clinical workbook, matching CSV, WGBS sample workbook, and output directory.")
}
names(args) <- c("clinical", "matching", "sample_info", "output")
dir.create(args[["output"]], recursive = TRUE, showWarnings = FALSE)

write_result <- function(x, name) {
  write.table(
    x, file.path(args[["output"]], name), row.names = FALSE, quote = FALSE,
    sep = "\t", na = "", fileEncoding = "UTF-8"
  )
}
read_excel <- function(path) {
  x <- openxlsx::read.xlsx(path, sheet = 1, check.names = FALSE, skipEmptyRows = FALSE)
  names(x) <- enc2utf8(names(x))
  x
}
number <- function(x, name) {
  y <- trimws(as.character(x))
  is_missing <- is.na(y) | tolower(y) %in% c("", "na", "n/a", "nan", "null", "--")
  y[is_missing] <- NA_character_
  n <- suppressWarnings(as.numeric(y))
  if (any(!is.finite(n) & !is_missing)) {
    stop("Non-numeric or non-finite entries in ", name)
  }
  n
}
clean_id <- function(x) trimws(as.character(x))

raw <- read_excel(args[["clinical"]])
sample_info <- read_excel(args[["sample_info"]])
matching <- read.csv(
  args[["matching"]], skip = 1, header = FALSE, check.names = FALSE,
  col.names = c("row", "NO2", "gdm", "maternal_age", "pre_bmi", "sex",
                "age_years", "lung_stratum", "distance", "subclass"),
  colClasses = "character"
)
stopifnot(
  nrow(raw) == 60L, nrow(matching) == 60L, nrow(sample_info) == 60L,
  !anyDuplicated(clean_id(raw$NO2)), !anyDuplicated(clean_id(matching$NO2)),
  !anyDuplicated(clean_id(sample_info$NO2)),
  !anyNA(raw$NO2), !anyNA(matching$NO2), !anyNA(sample_info$NO2)
)
order_match <- match(clean_id(raw$NO2), clean_id(matching$NO2))
order_wgbs <- match(clean_id(raw$NO2), clean_id(sample_info$NO2))
stopifnot(!anyNA(order_match), !anyNA(order_wgbs))
matching <- matching[order_match, ]
sample_info <- sample_info[order_wgbs, ]

gdm <- number(raw$diabetes, "diabetes")
sex <- number(raw$sex1, "sex1")
age <- number(matching$age_years, "age in matching records")
lung <- number(matching$lung_stratum, "lung stratum")
pair_sheet_sex <- match(
  trimws(iconv(matching$sex, from = "GB18030", to = "UTF-8")),
  c("\u7537", "\u5973")
)
stopifnot(
  all(gdm %in% 0:1), all(sex %in% 1:2), identical(as.integer(table(gdm)), c(30L, 30L)),
  all(gdm == number(matching$gdm, "matching GDM")),
  all(gdm == as.integer(sample_info$Diagnosis == "GDM")),
  all(ifelse(sex == 1, "M", "F") == sample_info$Sex),
  !anyNA(pair_sheet_sex),
  all(age == number(sample_info$Age, "WGBS age")),
  all(is.finite(number(matching$subclass, "matching subclass")))
)
pairs <- paste(matching$lung_stratum, matching$subclass, sep = "_")
control_i <- which(gdm == 0)
gdm_i <- which(gdm == 1)
gdm_i <- gdm_i[match(pairs[control_i], pairs[gdm_i])]
stopifnot(!anyNA(gdm_i), !anyDuplicated(pairs[control_i]), !anyDuplicated(pairs[gdm_i]))
sex_male <- as.integer(sex == 1)
delta_sex <- sex_male[gdm_i] - sex_male[control_i]

# Use the study script's same-visit BMI calculation. The stored bmi column
# is a different series and is retained only for comparison in the audit.
weight <- number(raw[["\u4f53\u91cd"]], "follow-up weight")
height <- number(raw[["\u8eab\u9ad8"]], "follow-up height")
stopifnot(all(weight[is.finite(weight)] > 0), all(height[is.finite(height)] > 0))
bmi <- weight / (height / 100)^2
values <- list(
  maternal_age = number(raw$VAR7, "maternal age"),
  pre_bmi = number(raw$PBMI, "pre-pregnancy BMI"),
  weight_gain = number(raw$PWEIGAIN, "gestational weight gain"),
  gest_weeks = number(raw$GAW, "gestational age at delivery"),
  ogtt_fast = number(raw$GLUa1, "fasting OGTT"),
  ogtt_1h = number(raw$GLUb1, "1-hour OGTT"),
  ogtt_2h = number(raw$GLUc1, "2-hour OGTT"),
  birth_weight = number(raw$VAR59, "birth weight") / 1000,
  age_years = age,
  weight = weight,
  bmi = bmi,
  bf = number(raw[["\u4f53\u8102\u767e\u5206\u6bd4"]], "body fat percentage"),
  wc = number(raw[["\u8170\u56f4"]], "waist circumference"),
  glucose = number(raw[["\u8461\u8404\u7cd6"]], "child glucose"),
  insulin = number(raw[["\u80f0\u5c9b\u7d20"]], "child insulin"),
  hba1c = number(raw[["\u7cd6\u5316\u8840\u7ea2\u86cb\u767d"]], "HbA1c"),
  tc = number(raw[["\u603b\u80c6\u56fa\u9187"]], "total cholesterol"),
  hdl = number(raw[["\u9ad8\u5bc6\u5ea6\u8102\u86cb\u767d\u80c6\u56fa\u9187"]], "HDL-C"),
  ldl = number(raw[["\u4f4e\u5bc6\u5ea6\u8102\u86cb\u767d\u80c6\u56fa\u9187"]], "LDL-C"),
  tg = number(raw[["\u7518\u6cb9\u4e09\u916f"]], "triglycerides")
)
stopifnot(all(values$insulin[!is.na(values$insulin)] > 0))

labels <- c(
  maternal_age = "Maternal age (years)", pre_bmi = "Pre-pregnancy BMI (kg/m2)",
  weight_gain = "Gestational weight gain (kg)", gest_weeks = "Gestational age at delivery (weeks)",
  ogtt_fast = "OGTT glucose, fasting (mmol/L)", ogtt_1h = "OGTT glucose, 1 h (mmol/L)",
  ogtt_2h = "OGTT glucose, 2 h (mmol/L)", birth_weight = "Birth weight (kg)",
  age_years = "Age at follow-up (completed years)", weight = "Weight at follow-up (kg)",
  bmi = "BMI (kg/m2)", bf = "Body fat (%)", wc = "Waist circumference (cm)",
  glucose = "Fasting glucose (mmol/L)", insulin = "Fasting insulin (uIU/mL)",
  hba1c = "HbA1c (%)", tc = "Total cholesterol (mmol/L)", hdl = "HDL-C (mmol/L)",
  ldl = "LDL-C (mmol/L)", tg = "Triglycerides (mmol/L)"
)
summarize <- function(v) {
  v <- v[is.finite(v)]
  qs <- quantile(v, probs = c(.25, .50, .75), names = FALSE, type = 7)
  c(n = length(v), mean = mean(v), sd = sd(v), q1 = qs[1], median = qs[2], q3 = qs[3])
}
describe <- function(var) {
  ctrl <- summarize(values[[var]][control_i])
  exp <- summarize(values[[var]][gdm_i])
  data.frame(
    variable = var, characteristic = labels[[var]],
    statistic = if (var == "insulin") "median_iqr" else "mean_sd",
    as.list(c(setNames(ctrl,paste0("control_",names(ctrl))),
              setNames(exp,paste0("gdm_",names(exp))))),
    check.names = FALSE
  )
}
descriptive <- do.call(rbind, lapply(names(labels), describe))

categorical <- list(delivery = number(raw$delive, "delivery"),
                    education = number(raw$EDU, "schooling"),
                    parity = number(raw$chanci, "parity"),
                    gravidity = number(raw$yunci, "gravidity"),
                    child_sex = sex)
levels_used <- list(delivery = 0:1, education = c(0,1,3,4),
                    parity = 1:2, gravidity = 1:3, child_sex = 1:2)
category_rows <- lapply(names(categorical), function(var) {
  v <- categorical[[var]]
  lev <- levels_used[[var]]
  known <- v[is.finite(v)]
  stopifnot(all(known %in% lev))
  nc <- sum(is.finite(v[control_i]))
  ng <- sum(is.finite(v[gdm_i]))
  data.frame(
    variable = var, level = lev, control_denominator = nc, gdm_denominator = ng,
    control_count = vapply(lev, function(x) sum(v[control_i] == x, na.rm = TRUE), integer(1)),
    gdm_count = vapply(lev, function(x) sum(v[gdm_i] == x, na.rm = TRUE), integer(1))
  )
})
categorical_table <- do.call(rbind,category_rows)

child_outcomes <- c("weight", "bmi", "bf", "wc", "glucose", "insulin",
                    "hba1c", "tc", "hdl", "ldl", "tg")
units <- c(weight = "kg", bmi = "kg/m2", bf = "percentage points", wc = "cm",
           glucose = "mmol/L", insulin = "geometric mean ratio", hba1c = "percentage points",
           tc = "mmol/L", hdl = "mmol/L", ldl = "mmol/L", tg = "mmol/L")

analyze_child <- function(var) {
  raw_values <- values[[var]]
  observed <- raw_values
  log_scale <- var == "insulin"
  if (log_scale) observed <- log(observed)
  compare <- is.finite(observed[control_i]) & is.finite(observed[gdm_i])
  d <- observed[gdm_i[compare]] - observed[control_i[compare]]
  ds <- delta_sex[compare]
  paired <- t.test(d, mu = 0, alternative = "two.sided")
  model <- lm(d ~ ds)
  X <- model.matrix(model)
  if (model$rank != 2L) stop("Could not identify a sex-adjusted pair contrast for ",var)
  inverse_crossproduct <- chol2inv(chol(crossprod(X)))
  scaled_X <- X * (resid(model) / (1 - hatvalues(model)))
  adjusted_vcov <- inverse_crossproduct %*% crossprod(scaled_X) %*% inverse_crossproduct
  adjusted_effect <- unname(coef(model)[1])
  adjusted_se <- sqrt(adjusted_vcov[1,1])
  df <- df.residual(model)
  cutoff <- qt(.975, df)
  adjusted_ci <- adjusted_effect + c(-1,1)*cutoff*adjusted_se
  adjusted_p <- 2 * pt(-abs(adjusted_effect / adjusted_se), df)

  # Refit on the individual observations with pair fixed effects to verify
  # that the coefficient equals the within-pair difference model.
  pair_data <- data.frame(
    outcome = c(observed[control_i[compare]], observed[gdm_i[compare]]),
    exposure = rep(c(0,1), each = sum(compare)),
    male = c(sex_male[control_i[compare]], sex_male[gdm_i[compare]]),
    pair = factor(rep(seq_len(sum(compare)), times = 2))
  )
  equivalent <- lm(outcome ~ exposure + male + pair, data = pair_data)
  stopifnot(
    isTRUE(all.equal(adjusted_effect, unname(coef(equivalent)["exposure"]), tolerance = 1e-9)),
    isTRUE(all.equal(df, df.residual(equivalent)))
  )

  unadjusted <- c(unname(paired$estimate), unname(paired$conf.int[1:2]))
  adjusted <- c(adjusted_effect, adjusted_ci)
  if (log_scale) {
    unadjusted <- exp(unadjusted)
    adjusted <- exp(adjusted)
  }

  # Reproduction of the manuscript's available-case unpaired comparison,
  # kept as an audit alongside, not in the adjusted multiplicity family.
  manuscript_fit <- t.test(raw_values[gdm_i], raw_values[control_i], var.equal = TRUE)
  data.frame(
    variable = var, characteristic = labels[[var]], unit = units[[var]],
    control_n = sum(is.finite(raw_values[control_i])), gdm_n = sum(is.finite(raw_values[gdm_i])),
    complete_pairs = sum(compare), sex_discordant_pairs = sum(ds != 0),
    paired_effect = unadjusted[1], paired_ci_low = unadjusted[2], paired_ci_high = unadjusted[3],
    paired_p = paired$p.value,
    sex_adjusted_effect = adjusted[1], sex_adjusted_ci_low = adjusted[2], sex_adjusted_ci_high = adjusted[3],
    sex_adjusted_p = adjusted_p, legacy_unpaired_p = manuscript_fit$p.value
  )
}
effects <- do.call(rbind, lapply(child_outcomes, analyze_child))
effects$sex_adjusted_bh_fdr <- p.adjust(effects$sex_adjusted_p, method = "BH", n = length(child_outcomes))
stopifnot(all(effects$sex_adjusted_bh_fdr >= effects$sex_adjusted_p - 1e-12))

# Cross-check the mapped clinical OGTT values against the other study file.
for (name in c("GLUa1","GLUb1","GLUc1")) {
  stopifnot(isTRUE(all.equal(
    number(raw[[name]], name), number(sample_info[[name]], name), tolerance = 1e-9
  )))
}

# IADPSG 2010 75-g OGTT thresholds in mmol/L, used solely for source reconciliation.
ogtt <- cbind(values$ogtt_fast, values$ogtt_1h, values$ogtt_2h)
above <- sweep(ogtt, 2, c(5.1,10.0,8.5), FUN = ">=")
stopifnot(!anyNA(above))
reaches_any <- rowSums(above) > 0L
ogtt_audit <- do.call(rbind, lapply(c(0,1), function(group) {
  w <- gdm == group
  data.frame(
    group = if (group == 0) "Control" else "GDM",
    n = sum(w), fasting_reaches = sum(w & above[,1]),
    one_hour_reaches = sum(w & above[,2]), two_hour_reaches = sum(w & above[,3]),
    any_reaches = sum(w & reaches_any), none_reaches = sum(w & !reaches_any)
  )
}))
inconsistent <- which(reaches_any != (gdm == 1))
ogtt_review <- data.frame(
  source_excel_row = inconsistent + 1L,
  original_group = ifelse(gdm[inconsistent] == 1, "GDM", "Control"),
  category = ifelse(reaches_any[inconsistent], "At least one threshold reached", "All three values below thresholds"),
  fasting_reaches = above[inconsistent,1], one_hour_reaches = above[inconsistent,2],
  two_hour_reaches = above[inconsistent,3]
)

qc <- data.frame(
  participants = nrow(raw), pairs = length(unique(pairs)),
  sex_discordant_pairs = sum(delta_sex != 0), matching_sex_mismatches = sum(pair_sheet_sex != sex),
  matching_lung_mismatches = sum(lung != number(raw$lung_in, "clinical lung stratum"), na.rm = TRUE),
  lung_stratum_0_pairs = sum(lung[control_i] == 0),
  lung_stratum_1_pairs = sum(lung[control_i] == 1), traits = length(child_outcomes),
  ogtt_discordant = length(inconsistent),
  stored_bmi_differs_from_derived = sum(abs(number(raw$bmi,"stored BMI") - bmi) > .01, na.rm = TRUE),
  R_version = R.version.string
)

write_result(descriptive, "descriptive.tsv")
write_result(categorical_table, "categorical.tsv")
write_result(effects, "adjusted.tsv")
write_result(ogtt_audit, "ogtt_audit.tsv")
write_result(ogtt_review, "ogtt_review_rows.tsv")
write_result(qc, "analysis_qc.tsv")
cat("Analysis completed for",nrow(raw),"participants in",qc$pairs,"matched pairs.\n")
print(effects[, c("variable","control_n","gdm_n","complete_pairs","paired_p","sex_adjusted_effect",
                 "sex_adjusted_ci_low","sex_adjusted_ci_high","sex_adjusted_p",
                 "sex_adjusted_bh_fdr","legacy_unpaired_p")], row.names=FALSE, digits=6)
print(ogtt_audit, row.names=FALSE)



# The paired, two-level parity test reported in the revised Table 1.
parity_control <- categorical$parity[control_i]
parity_gdm <- categorical$parity[gdm_i]
discordant <- is.finite(parity_control) & is.finite(parity_gdm) & parity_control != parity_gdm
discordant_n <- sum(discordant)
discordant_control_first <- sum(discordant & parity_control == 1, na.rm = TRUE)
parity_p <- if (discordant_n > 0L) binom.test(discordant_control_first, discordant_n)$p.value else 1
write_result(data.frame(paired_p = parity_p), "parity_test.tsv")
