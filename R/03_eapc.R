# ========================================================================
# 03. Estimated annual percentage change (EAPC) of risk-attributable ADOD DALYs
# ------------------------------------------------------------------------
# For each risk factor (air pollution, high FPG, high BMI, tobacco), fits a
# log-linear regression of the metric (PAF or age-standardised attributable
# rate) on calendar year over 1990-2023 (n = 34) and reports EAPC = (exp(beta)
# - 1) * 100 with a 95% confidence interval from the t-distribution
# (df = n - 2).
#
# Inputs (under 补充数据/RF01 + RF02):
#   IHME-GBD_2023_DATA-9f27aa0d-1.csv
#   IHME-GBD_2023_DATA-9f27aa0d-2.csv
#
# Outputs (分析结果/):
#   eapc_results.csv   one row per (metric, risk) with EAPC + 95% CI
#   eapc_results.txt   human-readable table
# ------------------------------------------------------------------------
# Run (from project root):
#   Rscript 分析脚本/R/03_eapc.R
# ========================================================================

proj_root <- normalizePath(getwd())

find_one <- function(pattern, root = proj_root) {
  hits <- list.files(root, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(hits) == 0) stop("Not found: ", pattern)
  hits[1]
}

rf01 <- find_one("^IHME-GBD_2023_DATA-9f27aa0d-1\\.csv$")
rf02 <- find_one("^IHME-GBD_2023_DATA-9f27aa0d-2\\.csv$")
cat("[input] RF01 =", rf01, "\n")
cat("[input] RF02 =", rf02, "\n\n")

d <- rbind(
  read.csv(rf01, check.names = FALSE, stringsAsFactors = FALSE),
  read.csv(rf02, check.names = FALSE, stringsAsFactors = FALSE)
)
cat(sprintf("Loaded %d rows from RF01 + RF02\n", nrow(d)))

ADOD <- "Alzheimer's disease and other dementias"
DALY <- "DALYs (Disability-Adjusted Life Years)"
RISKS <- c("Air pollution", "High fasting plasma glucose",
           "High body-mass index", "Tobacco")
YEARS <- 1990:2023

series <- function(rei, metric, age) {
  out <- numeric(length(YEARS))
  for (i in seq_along(YEARS)) {
    y <- YEARS[i]
    row <- d[d$cause_name == ADOD & d$rei_name == rei &
             d$measure_name == DALY & d$year == y &
             d$metric_name == metric & d$age_name == age &
             d$sex_name == "Both", ]
    out[i] <- if (nrow(row) == 0) NA_real_ else as.numeric(row$val[1])
  }
  out
}

eapc <- function(years, vals) {
  keep <- !is.na(vals) & vals > 0
  if (sum(keep) < 3) return(NULL)
  yr <- years[keep]
  ly <- log(vals[keep])
  n  <- length(yr)
  fit  <- lm(ly ~ yr)
  beta <- unname(coef(fit)[2])
  se   <- summary(fit)$coefficients[2, "Std. Error"]
  tc   <- qt(0.975, df = n - 2)
  list(eapc = (exp(beta) - 1) * 100,
       lo   = (exp(beta - tc * se) - 1) * 100,
       hi   = (exp(beta + tc * se) - 1) * 100,
       n    = n,
       dropped = length(vals) - n)
}

# Two metrics: PAF (%) and age-standardised attributable rate per 100k
specs <- list(
  list(metric = "Percent", age = "All ages",        label = "PAF (%)",                                  scale = 100.0),
  list(metric = "Rate",    age = "Age-standardized", label = "Attributable ASR (per 100,000)",          scale = 1.0)
)

out_rows <- list()
lines <- character()
for (sp in specs) {
  lines <- c(lines,
             sprintf("\n================  EAPC of %s, 1990-2023  ================", sp$label),
             sprintf("%-34s %8s %8s %10s %20s   Sig?", "Risk", "1990", "2023", "EAPC/yr", "95% CI"),
             strrep("-", 92))
  for (rei in RISKS) {
    v <- series(rei, sp$metric, sp$age)
    res <- eapc(YEARS, v)
    if (is.null(res)) {
      lines <- c(lines, sprintf("%-34s  [insufficient data]", rei)); next
    }
    sig <- if (res$lo > 0 || res$hi < 0) "YES" else "no"
    v0 <- if (is.na(v[1]))            NA_real_ else v[1]            * sp$scale
    vN <- if (is.na(v[length(v)]))    NA_real_ else v[length(v)]    * sp$scale
    note <- sprintf("  [n=%d%s]", res$n,
                    if (res$dropped > 0) sprintf(", dropped %d non-positive", res$dropped) else "")
    lines <- c(lines, sprintf("%-34s %8.2f %8.2f %9.2f%%  (%6.2f, %6.2f)   %s%s",
                              rei, v0, vN, res$eapc, res$lo, res$hi, sig, note))
    out_rows[[length(out_rows) + 1L]] <- data.frame(
      metric = sp$label, risk = rei,
      val_1990 = sprintf("%.3f", v0), val_2023 = sprintf("%.3f", vN),
      EAPC_pct = sprintf("%.3f", res$eapc),
      CI_low   = sprintf("%.3f", res$lo),
      CI_high  = sprintf("%.3f", res$hi),
      n_points = res$n, significant = sig,
      stringsAsFactors = FALSE)
  }
}

# ---- write outputs -----------------------------------------------------
out_dir <- file.path(proj_root, "分析结果")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(c("EAPC of risk-attributable dementia (ADOD) DALY burden, China, 1990-2023",
             sprintf("Time points used: 1990-2023 (n=%d)", length(YEARS)),
             "Data source: GBD 2023 Risk Factors (IHME-GBD_2023_DATA-9f27aa0d-{1,2}.csv)",
             lines),
           file.path(out_dir, "eapc_results.txt"),
           useBytes = TRUE)
out_df <- do.call(rbind, out_rows)
write.csv(out_df, file.path(out_dir, "eapc_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat(paste(lines, collapse = "\n"), "\n")
cat("\nWrote:\n  ", file.path(out_dir, "eapc_results.csv"), "\n  ",
    file.path(out_dir, "eapc_results.txt"), "\n")
