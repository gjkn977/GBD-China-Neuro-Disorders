# ========================================================================
# 01. Three-factor Das Gupta decomposition of changes in neurological burden
# ------------------------------------------------------------------------
# Decomposes the 1990 → 2023 change in absolute burden (counts) into three
# additive drivers: population growth, population ageing, and age-specific
# (epidemiological) rate change. Uses 20 five-year age groups (<5 → 95+).
#
# Decomposition (N = P * sum_a s_a r_a; symmetric two-step Das Gupta):
#   growth = (P1 - P0) * mean(Q0, Q1)
#   ageing = mean(P0, P1) * sum_a mean(r0, r1) * (s1 - s0)
#   epi    = mean(P0, P1) * sum_a mean(s0, s1) * (r1 - r0)
# Closure: growth + ageing + epi = N1 - N0 (to machine precision).
#
# Inputs (under 补充数据/):
#   IHME-GBD_2023_DATA-*.csv  (cause × age × sex × measure × year × val)
#   population_China.csv      (age × sex × year × pop)
#
# Outputs (分析结果/):
#   decomposition_results.csv   one row per (cause, measure) with absolute
#                               contributions and percentage of net change
#   decomposition_results.txt   human-readable summary table
# ------------------------------------------------------------------------
# Run (from project root):
#   Rscript 分析脚本/R/01_decomposition_3factor.R
# ========================================================================

suppressPackageStartupMessages({
  library(dplyr)
})

proj_root <- normalizePath(getwd())

# ---- locate inputs (search recursively) --------------------------------
find_one <- function(pattern, root = proj_root) {
  hits <- list.files(root, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(hits) == 0) stop("Not found: ", pattern)
  hits[1]
}

burden_csv <- find_one("^IHME-GBD_2023_DATA-.*\\.csv$")
pop_csv    <- find_one("^population_China.*\\.csv$")
cat("[input] burden =", burden_csv, "\n")
cat("[input] pop    =", pop_csv,    "\n\n")

AGE20 <- c("<5 years", "5-9 years", "10-14 years", "15-19 years", "20-24 years",
           "25-29 years", "30-34 years", "35-39 years", "40-44 years", "45-49 years",
           "50-54 years", "55-59 years", "60-64 years", "65-69 years", "70-74 years",
           "75-79 years", "80-84 years", "85-89 years", "90-94 years", "95+ years")
Y0 <- 1990L; Y1 <- 2023L
SEX <- "Both"
MEASURES <- c("Prevalence", "DALYs (Disability-Adjusted Life Years)", "Deaths", "Incidence")
CAUSES   <- c("Neurological disorders", "Alzheimer's disease and other dementias",
              "Parkinson's disease", "Idiopathic epilepsy", "Multiple sclerosis",
              "Headache disorders", "Migraine")

b <- read.csv(burden_csv, check.names = FALSE, stringsAsFactors = FALSE)
b <- b[b$metric_name == "Number" & b$sex_name == SEX &
       b$age_name %in% AGE20 & b$year %in% c(Y0, Y1), ]

p <- read.csv(pop_csv, check.names = FALSE, stringsAsFactors = FALSE)
p <- p[p$sex == SEX & p$age %in% AGE20 & p$year %in% c(Y0, Y1), ]

# Lookup tables
POP <- setNames(as.numeric(p$pop), paste(p$year, p$age, sep = "|"))
CNT <- setNames(as.numeric(b$val), paste(b$cause_name, b$measure_name, b$year, b$age_name, sep = "|"))

decompose <- function(cause, measure) {
  pop0 <- vapply(AGE20, function(a) unname(POP[paste(Y0, a, sep = "|")]), numeric(1))
  pop1 <- vapply(AGE20, function(a) unname(POP[paste(Y1, a, sep = "|")]), numeric(1))
  cnt0 <- vapply(AGE20, function(a) {
    v <- CNT[paste(cause, measure, Y0, a, sep = "|")]
    if (is.na(v)) 0 else unname(v)
  }, numeric(1))
  cnt1 <- vapply(AGE20, function(a) {
    v <- CNT[paste(cause, measure, Y1, a, sep = "|")]
    if (is.na(v)) 0 else unname(v)
  }, numeric(1))
  P0 <- sum(pop0); P1 <- sum(pop1)
  s0 <- pop0 / P0; s1 <- pop1 / P1
  r0 <- ifelse(pop0 > 0, cnt0 / pop0, 0)
  r1 <- ifelse(pop1 > 0, cnt1 / pop1, 0)
  Q0 <- sum(s0 * r0); Q1 <- sum(s1 * r1)
  N0 <- sum(cnt0); N1 <- sum(cnt1)
  growth <- (Q0 + Q1) / 2 * (P1 - P0)
  ageing <- (P0 + P1) / 2 * sum((r0 + r1) / 2 * (s1 - s0))
  epi    <- (P0 + P1) / 2 * sum((s0 + s1) / 2 * (r1 - r0))
  list(cause = cause, measure = measure, N0 = N0, N1 = N1, dN = N1 - N0,
       growth = growth, ageing = ageing, epi = epi,
       check = growth + ageing + epi - (N1 - N0))
}

results <- list()
for (m in MEASURES) for (c in CAUSES) {
  results[[length(results) + 1L]] <- decompose(c, m)
}

# ---- write outputs -----------------------------------------------------
out_dir <- file.path(proj_root, "分析结果")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

short <- c("Prevalence" = "Prev",
           "DALYs (Disability-Adjusted Life Years)" = "DALYs",
           "Deaths" = "Deaths", "Incidence" = "Inc")

lines <- character()
lines[1] <- sprintf("%-42s %-8s %12s %12s %12s %8s %8s %8s",
                    "Cause", "Measure", "1990", "2023", "delta", "Grw%", "Age%", "Epi%")
for (r in results) {
  dN <- r$dN
  pct <- function(x) if (abs(dN) > 0) sprintf("%6.1f", 100 * x / dN) else "    NA"
  lines[length(lines) + 1L] <- sprintf(
    "%-42s %-8s %10.2fM %10.2fM %10.2fM %8s %8s %8s",
    substr(r$cause, 1, 42), short[r$measure],
    r$N0 / 1e6, r$N1 / 1e6, dN / 1e6,
    pct(r$growth), pct(r$ageing), pct(r$epi))
}
writeLines(lines, file.path(out_dir, "decomposition_results.txt"), useBytes = TRUE)

df <- do.call(rbind, lapply(results, function(r) {
  dN <- r$dN
  pct <- function(x) if (abs(dN) > 0) sprintf("%.2f", 100 * x / dN) else NA_character_
  data.frame(
    cause = r$cause, measure = r$measure,
    N_1990 = sprintf("%.1f", r$N0), N_2023 = sprintf("%.1f", r$N1),
    abs_change = sprintf("%.1f", dN),
    growth_effect = sprintf("%.1f", r$growth),
    ageing_effect = sprintf("%.1f", r$ageing),
    epi_effect    = sprintf("%.1f", r$epi),
    growth_pct = pct(r$growth), ageing_pct = pct(r$ageing), epi_pct = pct(r$epi),
    stringsAsFactors = FALSE)
}))
write.csv(df, file.path(out_dir, "decomposition_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

max_check <- max(abs(vapply(results, function(r) r$check, numeric(1))))
cat(sprintf("\nmax |closure error| = %.3e (Das Gupta closure check; should be ~0)\n", max_check))
cat("Wrote:\n  ", file.path(out_dir, "decomposition_results.csv"), "\n  ",
    file.path(out_dir, "decomposition_results.txt"), "\n")
