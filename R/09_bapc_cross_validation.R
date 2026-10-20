# ========================================================================
# 09. Bayesian Age-Period-Cohort (BAPC) cross-validation of dementia/PD
#     prevalence projection
# ------------------------------------------------------------------------
# Fits a BAPC model (second-order RW on age, penalised-drift on period,
# cohort excluded) via INLA classic-mode and projects ADOD/PD prevalence
# to a configurable horizon. Used in the manuscript as an independent
# medium-term (2035) cross-check on the proportional-change projection
# (04_proportional_change_projection.R).
#
# Required R packages: BAPC, INLA
#   - INLA install:  install.packages("INLA",
#                      repos = c(getOption("repos"),
#                                INLA = "https://inla.r-inla-download.org/R/stable"),
#                      dep = TRUE)
#   - BAPC install:  install.packages("BAPC",
#                      repos = "http://R-Forge.R-project.org")
#
# Inputs (per cause × sex CSV under model_inputs/bapc/):
#   cases_<cause>_Prevalence_<sex>.csv   age × year matrix of observed cases
#   pop_<sex>.csv                        age × year matrix of population
#   std_pop_20.csv                       20-group standard population weights
#
# Output:
#   bapc_official_prevalence_<endyear>_<model_tag>.csv
#
# Environment variables (optional):
#   BAPC_NPREDICT       forecast horizon in years (default 27 -> 2050)
#                       set to 12 for the mid-horizon (2035) cross-check
#   BAPC_PERIOD_U       penalised-drift PC prior scale (default 0.05)
#   BAPC_SEXES          comma-separated sex labels (default "Both")
#   BAPC_PERIOD_INCLUDE "true" to include period effect; "false" -> age_only
#   BAPC_PERIOD_MODEL   "drift" (default) or "rw2"
# ------------------------------------------------------------------------
# Run (from project root):
#   Rscript 分析脚本/R/09_bapc_cross_validation.R
# ========================================================================

extra_lib <- Sys.getenv("BAPC_LIBRARY", "")
if (nzchar(extra_lib)) .libPaths(c(extra_lib, .libPaths()))
suppressMessages(library(BAPC))
INLA::inla.setOption(inla.mode = "classic", num.threads = "1:1")

proj_root <- normalizePath(getwd())

input_dir <- Sys.getenv("BAPC_INPUT_DIR", file.path(proj_root, "data/derived/bapc"))
if (!dir.exists(input_dir)) stop("Run python scripts/build_bapc_inputs.py first: ", input_dir)
cat("[input] BAPC inputs =", input_dir, "\n")

setwd(tempdir())   # INLA writes scratch files under cwd

period_u <- as.numeric(Sys.getenv("BAPC_PERIOD_U", "0.05"))
npred <- as.integer(Sys.getenv("BAPC_NPREDICT", "27"))
sexes <- strsplit(Sys.getenv("BAPC_SEXES", "Both"), ",", fixed = TRUE)[[1]]
period_include <- tolower(Sys.getenv("BAPC_PERIOD_INCLUDE", "true")) %in% c("1", "true", "yes")
period_model <- Sys.getenv("BAPC_PERIOD_MODEL", "drift")
model_tag <- if (period_include) {
  sprintf("period_%s_u_%s", period_model, gsub("\\.", "p", Sys.getenv("BAPC_PERIOD_U", "0.05")))
} else {
  "age_only"
}

out_dir <- Sys.getenv("BAPC_OUTPUT_DIR", file.path(proj_root, "results/bapc"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_path <- file.path(out_dir, sprintf("bapc_prevalence_%d_%s.csv",
                                       2023L + npred, model_tag))

read_df <- function(path) {
  read.csv(path, row.names = 1, check.names = FALSE)
}

make_cases <- function(cause, sex, pop) {
  hist <- read_df(file.path(input_dir, sprintf("cases_%s_Prevalence_%s.csv", cause, sex)))
  cases <- as.data.frame(
    matrix(NA_real_, nrow = nrow(pop), ncol = ncol(pop), dimnames = dimnames(pop)),
    check.names = FALSE
  )
  cases[rownames(hist), colnames(hist)] <- round(as.matrix(hist))
  cases
}

summarise_fit <- function(fit, pop, cause, sex) {
  fit <- qapc(fit, percentiles = c(0.025, 0.5, 0.975))
  age_rate <- agespec.rate(fit)
  years <- rownames(pop)

  total_count_from_rate_col <- function(col) {
    sapply(years, function(yr) {
      sum(sapply(seq_along(age_rate), function(i) {
        age <- colnames(pop)[i]
        as.numeric(age_rate[[i]][yr, col]) * as.numeric(pop[yr, age])
      }), na.rm = TRUE)
    })
  }

  count_median <- total_count_from_rate_col("0.5Q")

  asr <- agestd.rate(fit) * 1e5
  data.frame(
    cause = cause,
    sex = sex,
    year = as.integer(years),
    count_median = as.numeric(count_median),
    asr_mean = as.numeric(asr[, "mean"]),
    asr_median = if ("0.5Q" %in% colnames(asr)) as.numeric(asr[, "0.5Q"]) else NA_real_,
    asr_lo = if ("0.025Q" %in% colnames(asr)) as.numeric(asr[, "0.025Q"]) else NA_real_,
    asr_hi = if ("0.975Q" %in% colnames(asr)) as.numeric(asr[, "0.975Q"]) else NA_real_,
    stringsAsFactors = FALSE
  )
}

fit_one <- function(cause, sex, stdweight) {
  pop <- read_df(file.path(input_dir, sprintf("pop_%s.csv", sex)))
  pop <- pop[as.integer(rownames(pop)) <= 2023L + npred, , drop = FALSE]
  cases <- make_cases(cause, sex, pop)
  apc <- APCList(cases, pop, gf = 5)

  stable_model <- list(
    age = list(model = "rw2", prior = "pc.prec", param = c(1, 0.01), scale.model = TRUE),
    period = list(include = period_include, model = period_model, prior = "pc.prec", param = c(period_u, 0.01), scale.model = TRUE),
    cohort = list(include = FALSE),
    overdis = list(include = FALSE)
  )

  fit <- BAPC(
    apc,
    predict = list(npredict = npred, retro = FALSE),
    model = stable_model,
    stdweight = stdweight,
    verbose = FALSE
  )
  summarise_fit(fit, pop, cause, sex)
}

std <- read.csv(file.path(input_dir, "std_pop_20.csv"), check.names = FALSE)
stdweight <- std$std_population / sum(std$std_population)

results <- list()
for (cause in c("ADOD", "PD")) {
  for (sex in sexes) {
    key <- paste(cause, sex)
    cat("Running", key, "\n")
    results[[key]] <- tryCatch(
      fit_one(cause, sex, stdweight),
      error = function(e) {
        cat("  FAILED:", conditionMessage(e), "\n")
        NULL
      }
    )
    if (is.null(results[[key]])) {
      next
    }
    row_2023 <- results[[key]][results[[key]]$year == 2023, ]
    row_end <- results[[key]][results[[key]]$year == (2023L + npred), ]
    cat(sprintf(
      "  2023 count %.0f; %d count %.0f; %d ASR %.1f per 100k\n",
      row_2023$count_median,
      2023L + npred, row_end$count_median,
      2023L + npred, row_end$asr_mean
    ))
  }
}

all_results <- do.call(rbind, results)
if (is.null(all_results)) {
  stop("No BAPC models completed successfully.")
}
stopifnot(nrow(all_results) == 2L * length(sexes) * (34L + npred))
write.csv(all_results, out_path, row.names = FALSE)
cat("Wrote", out_path, "rows", nrow(all_results), "period_u", period_u, "\n")
