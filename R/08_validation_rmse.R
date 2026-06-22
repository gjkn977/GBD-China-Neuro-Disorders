# ========================================================================
# 08. Internal out-of-sample validation of the proportional-change projection
# ------------------------------------------------------------------------
# Fits the per-age log-linear projection model on 1990-2013 (training) and
# predicts age-standardised rates (ASRs) for 2014-2023 (test). Reports for
# each cause-measure series:
#   RMSE (absolute and as % of observed mean ASR)
#   bias = median(prediction error) (absolute and as %)
#
# Inputs:
#   model_inputs_bapc.csv  cause × age × sex × measure × year × cases × pop
#   age_stand.csv          GBD 2014 world standard population
# Output:
#   分析结果/validation_results.csv
# ------------------------------------------------------------------------
# Run (from project root):
#   Rscript 分析脚本/R/08_validation_rmse.R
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
cand_std <- c(
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/补充数据/age_stand.csv"),
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/Demo/age_stand.csv"),
  file.path(proj_root, "补充数据/age_stand.csv")
)
input_bapc <- cand_bapc[file.exists(cand_bapc)][1]
input_std  <- cand_std[file.exists(cand_std)][1]
if (is.na(input_bapc)) stop("model_inputs_bapc.csv not found")
if (is.na(input_std))  stop("age_stand.csv not found")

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

TRAIN <- 1990:2013
TEST  <- 2014:2023

asr_of <- function(year_rows) {
  rate <- year_rows$cases / year_rows$pop
  sum(rate * w_vec[as.character(year_rows$age_start)], na.rm = TRUE) * 1e5
}

results <- list()
for (cs in sort(unique(d$cause))) {
  for (ms in sort(unique(d$measure))) {
    sub  <- d[d$cause == cs & d$measure == ms & d$sex == "Both", ]
    if (nrow(sub) == 0) next
    ages <- sort(unique(sub$age_start))
    pred <- setNames(rep(0, length(TEST)), as.character(TEST))
    for (a in ages) {
      h    <- sub[sub$age_start == a & sub$year %in% TRAIN, ]
      h    <- h[order(h$year), ]
      rate <- h$cases / h$pop
      yr   <- as.numeric(h$year)
      pos  <- !is.na(rate) & rate > 0
      if (sum(pos) >= 3) {
        b  <- coef(lm(log(rate[pos]) ~ yr[pos]))
        b1 <- unname(b[2]); b0 <- unname(b[1])
        r13_obs <- rate[yr == 2013]
        r13 <- if (length(r13_obs) > 0 && r13_obs[1] > 0)
                  r13_obs[1] else exp(b0 + b1 * 2013)
      } else {
        b1  <- 0
        r13 <- if (length(rate)) tail(rate, 1) else 0
      }
      for (t in TEST) {
        popat <- sub$pop[sub$age_start == a & sub$year == t]
        if (length(popat) == 0) next
        w_a <- if (!is.null(w_vec[[as.character(a)]])) w_vec[[as.character(a)]] else 0
        pred[as.character(t)] <- pred[as.character(t)] +
          r13 * exp(b1 * (t - 2013)) * w_a * 1e5
      }
    }
    obs   <- vapply(TEST, function(t) asr_of(sub[sub$year == t, ]), numeric(1))
    errs  <- pred - obs
    omean <- mean(obs)
    rmse  <- sqrt(mean(errs^2))
    bias  <- median(errs)
    results[[length(results) + 1L]] <- data.frame(
      cause = cs, measure = ms,
      obs_mean = omean,
      rmse     = rmse,
      bias     = bias,
      rmse_pct = 100 * rmse / omean,
      bias_pct = 100 * bias / omean,
      stringsAsFactors = FALSE)
    cat(sprintf("%-28s %-10s | RMSE=%7.2f (%4.1f%%)  bias=%+7.2f (%+4.1f%%)\n",
                substr(cs, 1, 28), substr(ms, 1, 10),
                rmse, 100 * rmse / omean, bias, 100 * bias / omean))
  }
}

out_dir <- file.path(proj_root, "分析结果")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(do.call(rbind, results),
          file.path(out_dir, "validation_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("\nWrote: ", file.path(out_dir, "validation_results.csv"), "\n")
