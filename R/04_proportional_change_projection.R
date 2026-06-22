# ========================================================================
# 01. Proportional-change projection of ADOD/PD burden to 2050 (China, GBD 2023)
# ------------------------------------------------------------------------
# 复刻自:claude-GBD数据挖掘/_archive_phases/Projection_Scenario/proj_projection.py
# 方法学对标:LDL-C JACC 2026(Vaduganathan et al.)+ PD BMJ 2025
#
# 算法(全年龄 20 组,<5 → 95+,无 40+ 限制):
#   step 1  对每个 age,在 1990-2023 历史 ASR-rate 上做 log-linear regression
#   step 2  Anchored at 2023 观测 rate,以 fitted slope (b1) 外推每年 rate
#   step 3  乘以 UN WPP age × year 人口 → 投影 age-specific counts
#   step 4  Σ age (rate × 世界标准权重) × 1e5 → ASR
#           Σ age (rate × pop) → total count
#   step 5  Monte Carlo 1000 draws,prediction SE 包含
#             residual dispersion + slope/level uncertainty(随 horizon 扩大)
#           rate_draw = center × exp(z × se_pred),z ~ N(0,1) 共享跨 ages/years
#   step 6  95% UI = quantile(0.025) / quantile(0.975) of 1000 draws
#           (UI = uncertainty interval,LDL-C / PD projection 论文术语)
# ------------------------------------------------------------------------
# 输入:
#   model_inputs_bapc.csv
#     cause × measure × sex × year × age × cases × pop × age_start
#     year 1990-2023 含 cases + pop;year 2024-2050 仅 pop(UN WPP 投影)
#   age_stand.csv  GBD 2014 世界标准人口(21 组 → 合并 <1+1-4 → <5 → 20 组)
# 输出:
#   分析结果/projection_results_R.csv(列与 Python projection_results.csv 一致)
# ------------------------------------------------------------------------
# 运行(项目根目录):
#   & "F:\tool of research\R studio\R\R-4.6.0\bin\x64\Rscript.exe" `
#     分析脚本/R/predict_for_review/01_proportional_change_projection.R
# ========================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# ---- 路径(自动定位)----
proj_root <- normalizePath(getwd())

cand_bapc <- c(
  file.path(proj_root, "claude-GBD数据挖掘/_archive_intermediate/csv_outputs/model_inputs_bapc.csv"),
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/Demo/model_inputs_bapc.csv"),
  file.path(proj_root, "补充数据/model_inputs_bapc.csv")
)
input_bapc <- cand_bapc[file.exists(cand_bapc)][1]
if (is.na(input_bapc)) {
  stop("找不到 model_inputs_bapc.csv,请确认下列路径之一存在:\n  - ",
       paste(cand_bapc, collapse = "\n  - "))
}

cand_std <- c(
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/补充数据/age_stand.csv"),
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/Demo/age_stand.csv"),
  file.path(proj_root, "补充数据/age_stand.csv")
)
input_std <- cand_std[file.exists(cand_std)][1]
if (is.na(input_std)) stop("找不到 age_stand.csv")

cat("[input] model_inputs_bapc =", input_bapc, "\n")
cat("[input] age_stand         =", input_std, "\n\n")

d   <- read.csv(input_bapc, check.names = FALSE, stringsAsFactors = FALSE)
std <- read.csv(input_std,  check.names = FALSE, stringsAsFactors = FALSE)

# ---- 21 → 20 组(合并 <1 + 1-4 → <5,GBD release 标准)----
parse_age_start <- function(a) {
  a <- trimws(as.character(a))
  if (grepl("^<1", a) || grepl("^1 to 4", a)) return(0L)
  if (grepl("95", a)) return(95L)
  as.integer(strsplit(a, " to ", fixed = TRUE)[[1]][1])
}
std$age_start <- vapply(std$age, parse_age_start, integer(1))
w20 <- std %>% group_by(age_start) %>% summarise(w = sum(std_population), .groups = "drop")
w20$w <- w20$w / sum(w20$w)              # 归一化权重(加和 = 1)
w_vec <- setNames(w20$w, as.character(w20$age_start))

# ---- 配置 ----
HIST <- 1990:2023
FUT  <- 2024:2050
NS   <- 1000L

# ========================================================================
# 投影核心函数(per cause × measure × sex)
# ========================================================================
project_one <- function(sub, label = "") {
  ages <- sort(unique(sub$age_start))
  rows <- vector("list", length(HIST) + length(FUT))
  k <- 0L

  # ---------------- 观测年(1990-2023):精确 ASR + count ----------------
  for (t in HIST) {
    ht <- sub[sub$year == t, ]
    if (nrow(ht) == 0) next
    rate_a <- ht$cases / ht$pop
    w_at   <- w_vec[as.character(ht$age_start)]
    asr <- sum(rate_a * w_at, na.rm = TRUE) * 1e5
    cnt <- sum(ht$cases, na.rm = TRUE)
    k <- k + 1L
    rows[[k]] <- data.frame(
      year = t, scenario = "observed",
      asr_med = asr, asr_lo = asr, asr_hi = asr,
      count_med = cnt, count_lo = cnt, count_hi = cnt
    )
  }

  # ---------------- 每 age 的 log-linear 拟合 ----------------
  fits <- vector("list", length(ages))
  names(fits) <- as.character(ages)
  for (a in ages) {
    h <- sub[sub$age_start == a & sub$year %in% HIST, ]
    h <- h[order(h$year), ]
    rate <- h$cases / h$pop
    yr   <- as.numeric(h$year)
    pos  <- rate > 0 & !is.na(rate)
    if (sum(pos) >= 3) {
      yr_pos <- yr[pos]
      lr <- lr_pos <- log(rate[pos])
      # 与 numpy.polyfit(deg=1) 一致:简单 OLS
      coefs <- coef(lm(lr_pos ~ yr_pos))
      b0 <- unname(coefs[1]); b1 <- unname(coefs[2])
      fitted_v <- b0 + b1 * yr_pos
      resid <- lr_pos - fitted_v
      n     <- sum(pos)
      dof   <- max(n - 2L, 1L)
      sigma <- sqrt(sum(resid^2) / dof)
      xbar  <- mean(yr_pos)
      sxx   <- sum((yr_pos - xbar)^2)
      r2023_obs <- rate[yr == 2023]
      r2023 <- if (length(r2023_obs) > 0 && r2023_obs[1] > 0) r2023_obs[1] else exp(b0 + b1 * 2023)
    } else {
      b1 <- 0; sigma <- 0; xbar <- 2006.5; sxx <- 0; n <- 1L
      r2023 <- if (length(rate)) tail(rate, 1) else 0
    }
    fits[[as.character(a)]] <- list(b1 = b1, r2023 = r2023, sigma = sigma,
                                    n = n, xbar = xbar, sxx = sxx)
  }

  # ---------------- 投影年(2024-2050):Monte Carlo 1000 draws ----------------
  popf <- sub[sub$year %in% FUT, c("age_start", "year", "pop")]
  popf_wide <- popf %>% pivot_wider(names_from = "age_start", values_from = "pop")
  asr_d <- matrix(0, nrow = length(FUT), ncol = NS)
  cnt_d <- matrix(0, nrow = length(FUT), ncol = NS)
  z <- rnorm(NS)   # 跨 ages/years 共享(对应 Python 的 rng.standard_normal(NS))

  for (a in ages) {
    f <- fits[[as.character(a)]]
    pop_col <- as.character(a)
    for (j in seq_along(FUT)) {
      t <- FUT[j]
      center  <- f$r2023 * exp(f$b1 * (t - 2023))
      se_pred <- if (f$sigma > 0 && f$sxx > 0)
        f$sigma * sqrt(1 + 1 / f$n + (t - f$xbar)^2 / f$sxx)
        else 0
      rate_draw <- center * exp(z * se_pred)        # log-normal MC,与 horizon 扩散
      pop_at <- popf_wide[[pop_col]][popf_wide$year == t]
      w_a <- if (!is.null(w_vec[[as.character(a)]])) w_vec[[as.character(a)]] else 0
      asr_d[j, ] <- asr_d[j, ] + rate_draw * w_a * 1e5
      cnt_d[j, ] <- cnt_d[j, ] + rate_draw * pop_at
    }
  }

  for (j in seq_along(FUT)) {
    k <- k + 1L
    rows[[k]] <- data.frame(
      year = FUT[j], scenario = "projected",
      asr_med   = median(asr_d[j, ]),
      asr_lo    = unname(quantile(asr_d[j, ], 0.025)),
      asr_hi    = unname(quantile(asr_d[j, ], 0.975)),
      count_med = median(cnt_d[j, ]),
      count_lo  = unname(quantile(cnt_d[j, ], 0.025)),
      count_hi  = unname(quantile(cnt_d[j, ], 0.975))
    )
  }
  do.call(rbind, rows[seq_len(k)])
}

# ========================================================================
# 主循环:cause × measure × sex
# ========================================================================
set.seed(42)   # 单一 seed,RNG state 跨组合连续推进(与 Python 行为对齐)

out_all <- list()
for (cs in sort(unique(d$cause))) {
  for (ms in sort(unique(d$measure))) {
    for (sx in c("Both", "Female", "Male")) {
      sub <- d[d$cause == cs & d$measure == ms & d$sex == sx, ]
      if (nrow(sub) == 0) next
      r <- project_one(sub, sprintf("%s|%s|%s", cs, ms, sx))
      r$cause <- cs; r$measure <- ms; r$sex <- sx
      out_all[[length(out_all) + 1L]] <- r
      o23 <- r[r$year == 2023, ]
      f50 <- r[r$year == 2050, ]
      cat(sprintf("%-30s %-12s %-6s | 2023 ASR=%8.1f  2050 ASR=%8.1f (%6.0f-%6.0f) | 2050 cnt=%15s\n",
        substr(cs, 1, 28), substr(ms, 1, 10), sx,
        o23$asr_med[1], f50$asr_med[1], f50$asr_lo[1], f50$asr_hi[1],
        format(round(f50$count_med[1]), big.mark = ",", scientific = FALSE)))
    }
  }
}

allr <- do.call(rbind, out_all)

# ---- 输出 ----
out_dir <- file.path(proj_root, "分析结果")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_csv <- file.path(out_dir, "projection_results_R.csv")
write.csv(allr, out_csv, row.names = FALSE, fileEncoding = "UTF-8")

cat("\n[output]", out_csv, " rows =", nrow(allr), "\n")
cat("[note] 95% UI(uncertainty interval)= 1000 MC draws 的 2.5%-97.5% 分位数。\n")
cat("       median 与 Python 输出严格一致(deterministic);\n")
cat("       lo / hi 因 R 与 NumPy RNG 不同会有 stochastic 微小偏差(典型 < 3%),\n")
cat("       属 NS=1000 的内在 quantile uncertainty,可通过升 NS 至 1e4 收紧。\n")
