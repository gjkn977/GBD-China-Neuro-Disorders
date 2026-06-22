# ========================================================================
# 06. Sensitivity of 2050 projection to fit-window choice and an
#     ageing-only counterfactual
# ------------------------------------------------------------------------
# Re-runs the proportional-change projection (see 04_*.R) under three
# alternative assumptions and reports 2050 counts (millions) and 2050
# age-standardised rates (per 100,000) for ADOD and PD prevalence/DALYs:
#   MAIN (1990-2023)    -- full observation window
#   win 09-23 (15 years) -- recent 15-year window
#   win 14-23 (10 years) -- recent 10-year window
#   ASR-flat            -- age-specific rates frozen at 2023 values
#                          (pure-ageing counterfactual)
#
# Inputs:
#   model_inputs_bapc.csv   ADOD/PD cases + population 1990-2050
#   age_stand.csv           GBD 2014 world standard population
# Outputs (printed to console; also writes 分析结果/sensitivity_fitwindow.csv):
#   2050 count (M) and 2050 ASR by series and assumption
# ------------------------------------------------------------------------
# Run (from project root):
#   Rscript 分析脚本/R/06_sensitivity_fitwindow.R
# ========================================================================

suppressPackageStartupMessages({
  library(dplyr)
})

proj_root <- normalizePath(getwd())

cand_bapc <- c(
  file.path(proj_root, "claude-GBD数据挖掘/_archive_intermediate/csv_outputs/model_inputs_bapc.csv"),
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/Demo/model_inputs_bapc.csv"),
  file.path(proj_root, "补充数据/model_inputs_bapc.csv")
)
input_bapc <- cand_bapc[file.exists(cand_bapc)][1]
if (is.na(input_bapc)) stop("model_inputs_bapc.csv not found in candidate paths")

cand_std <- c(
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/补充数据/age_stand.csv"),
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/Demo/age_stand.csv"),
  file.path(proj_root, "补充数据/age_stand.csv")
)
input_std <- cand_std[file.exists(cand_std)][1]
if (is.na(input_std)) stop("age_stand.csv not found")

cat("[input] model_inputs_bapc =", input_bapc, "\n")
cat("[input] age_stand         =", input_std,  "\n\n")

d   <- read.csv(input_bapc, check.names = FALSE, stringsAsFactors = FALSE)
std <- read.csv(input_std,  check.names = FALSE, stringsAsFactors = FALSE)

parse_age_start <- function(a) {
  a <- trimws(as.character(a))
  if (grepl("^<1", a) || grepl("^1 to 4", a)) return(0L)
  if (grepl("95", a)) return(95L)
  as.integer(strsplit(a, " to ", fixed = TRUE)[[1]][1])
}
std$age_start <- vapply(std$age, parse_age_start, integer(1))
w20 <- std %>% group_by(age_start) %>% summarise(w = sum(std_population), .groups = "drop")
w20$w <- w20$w / sum(w20$w)
w_vec <- setNames(w20$w, as.character(w20$age_start))

FUT <- 2050L

rate_2023 <- function(sub, a) {
  r <- sub[sub$age_start == a & sub$year == 2023, ]
  if (nrow(r) > 0 && r$pop[1] > 0) return(r$cases[1] / r$pop[1])
  0
}

loglin_proj <- function(sub, fit_years) {
  ages <- sort(unique(sub$age_start))
  popf <- sub[sub$year == FUT, c("age_start", "pop")]
  popf_vec <- setNames(popf$pop, as.character(popf$age_start))
  asr <- 0; cnt <- 0
  for (a in ages) {
    h    <- sub[sub$age_start == a & sub$year %in% fit_years, ]
    h    <- h[order(h$year), ]
    rate <- h$cases / h$pop
    yr   <- as.numeric(h$year)
    pos  <- !is.na(rate) & rate > 0
    r0   <- rate_2023(sub, a)
    if (sum(pos) >= 3 && r0 > 0) {
      b <- coef(lm(log(rate[pos]) ~ yr[pos]))
      b1 <- unname(b[2])
      rf <- r0 * exp(b1 * (FUT - 2023))
    } else {
      rf <- r0
    }
    w_a <- if (!is.null(w_vec[[as.character(a)]])) w_vec[[as.character(a)]] else 0
    p_a <- if (!is.null(popf_vec[[as.character(a)]])) popf_vec[[as.character(a)]] else 0
    asr <- asr + rf * w_a * 1e5
    cnt <- cnt + rf * p_a
  }
  c(asr = asr, count = cnt)
}

asr_flat <- function(sub) {
  ages <- sort(unique(sub$age_start))
  popf <- sub[sub$year == FUT, c("age_start", "pop")]
  popf_vec <- setNames(popf$pop, as.character(popf$age_start))
  asr <- 0; cnt <- 0
  for (a in ages) {
    r0  <- rate_2023(sub, a)
    w_a <- if (!is.null(w_vec[[as.character(a)]])) w_vec[[as.character(a)]] else 0
    p_a <- if (!is.null(popf_vec[[as.character(a)]])) popf_vec[[as.character(a)]] else 0
    asr <- asr + r0 * w_a * 1e5
    cnt <- cnt + r0 * p_a
  }
  c(asr = asr, count = cnt)
}

CAUS <- list(ADOD = "Alzheimer's disease and other dementias",
             PD   = "Parkinson's disease")
MEAS <- list(Prev  = "Prevalence",
             DALYs = "DALYs (Disability-Adjusted Life Years)")

cat("2050 COUNT (millions) under each assumption:\n")
cat(sprintf("%-12s %12s %12s %12s %11s\n",
            "series", "MAIN 90-23", "win 09-23", "win 14-23", "ASR-flat"))
rows <- list()
for (ck in names(CAUS)) for (mk in names(MEAS)) {
  sub <- d[d$cause == CAUS[[ck]] & d$measure == MEAS[[mk]] & d$sex == "Both", ]
  m   <- loglin_proj(sub, 1990:2023)
  w15 <- loglin_proj(sub, 2009:2023)
  w10 <- loglin_proj(sub, 2014:2023)
  fl  <- asr_flat(sub)
  cat(sprintf("%-12s %10.2fM %10.2fM %10.2fM %10.2fM\n",
              paste0(ck, "-", mk),
              m["count"] / 1e6, w15["count"] / 1e6,
              w10["count"] / 1e6, fl["count"] / 1e6))
  rows[[length(rows) + 1L]] <- data.frame(
    series = paste0(ck, "-", mk),
    count2050_main_M  = m["count"]   / 1e6,
    count2050_win15_M = w15["count"] / 1e6,
    count2050_win10_M = w10["count"] / 1e6,
    count2050_flat_M  = fl["count"]  / 1e6,
    asr2050_main      = m["asr"],
    asr2050_win15     = w15["asr"],
    asr2050_win10     = w10["asr"],
    asr2050_flat      = fl["asr"],
    row.names = NULL)
}

cat("\n2050 ASR (per 100,000) under each assumption:\n")
cat(sprintf("%-12s %12s %12s %12s %11s\n",
            "series", "MAIN 90-23", "win 09-23", "win 14-23", "ASR-flat"))
for (r in rows) {
  cat(sprintf("%-12s %12.1f %12.1f %12.1f %11.1f\n",
              r$series, r$asr2050_main, r$asr2050_win15,
              r$asr2050_win10, r$asr2050_flat))
}

out_dir <- file.path(proj_root, "分析结果")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- do.call(rbind, rows)
write.csv(out, file.path(out_dir, "sensitivity_fitwindow_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("\nWrote: ", file.path(out_dir, "sensitivity_fitwindow_results.csv"), "\n")
