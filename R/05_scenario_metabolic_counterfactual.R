# ========================================================================
# 02. Scenario counterfactual projection: ADOD DALYs attributable to
#     metabolic risks(China,1990 → 2050),4 scenarios
# ------------------------------------------------------------------------
# 复刻自:claude-GBD数据挖掘/_archive_phases/Projection_Scenario/scenario_projection.py
# 方法学对标:LDL-C JACC 2026(Vaduganathan et al.)Figure 5 反事实情景
#
# 三步法 + 4 情景:
#   step 1  按 GBD 公开 PAF 把 ADOD DALYs 拆成 attributable / unattributable
#   step 2  外推 unattributable RATE(log-linear)× UN WPP 人口 → 未来 unattr counts
#           外推 PAF(logit-linear)→ natural 情景 PAF
#           PAF cap = min(natural,2 × paf_2023),clip [1e-6, 0.95]
#   step 3  attributable = unattr × PAF / (1 - PAF)
#           avoidable    = attr_natural - attr_scenario
#
# 4 情景:
#   - natural:logit-linear 外推 PAF(cap 2×2023)— 现状趋势延续
#   - halt   :PAF 锁定 2023 水平(代谢风险拐点假设)
#   - red10  :PAF 线性下降 10% by 2050(政策温和)
#   - red20  :PAF 线性下降 20% by 2050(政策激进)
#
# 95% UI:
#   - attr / unattr / tot 是 deterministic 全 ages 求和(无 MC)
#   - attr_lo / attr_hi 是 1000 draws 的 quantile(2.5%/97.5%)
#   - 共享 z_un(unattr trend)+ z_pf(PAF trend),两者 independent
#   - halt / red10 / red20 的 PAF 是 by design 固定/线性,无 PAF 维度抖动,
#     仅 unattr trend 抖动 → 95% UI 窄于 natural(与 LDL-C Fig 5 一致)
# ------------------------------------------------------------------------
# 输入:
#   model_inputs_bapc.csv                  ADOD DALYs cases × pop(1990-2050)
#   model_inputs_scenario_ADOD_metabolic.csv  PAF for 3 rei × DALYs × age(40+)
# 输出:
#   分析结果/scenario_results_ADOD_metabolic_R.csv
# ------------------------------------------------------------------------
# 运行(项目根目录):
#   & "F:\tool of research\R studio\R\R-4.6.0\bin\x64\Rscript.exe" `
#     分析脚本/R/predict_for_review/02_scenario_metabolic_counterfactual.R
# ========================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# ---- 路径 ----
proj_root <- normalizePath(getwd())

cand_bapc <- c(
  file.path(proj_root, "claude-GBD数据挖掘/_archive_intermediate/csv_outputs/model_inputs_bapc.csv"),
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/Demo/model_inputs_bapc.csv"),
  file.path(proj_root, "补充数据/model_inputs_bapc.csv")
)
cand_scn <- c(
  file.path(proj_root, "claude-GBD数据挖掘/_archive_intermediate/csv_outputs/model_inputs_scenario_ADOD_metabolic.csv"),
  file.path(proj_root, "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/Demo/model_inputs_scenario_ADOD_metabolic.csv"),
  file.path(proj_root, "补充数据/model_inputs_scenario_ADOD_metabolic.csv")
)
input_bapc <- cand_bapc[file.exists(cand_bapc)][1]
input_scn  <- cand_scn[file.exists(cand_scn)][1]
if (is.na(input_bapc)) stop("找不到 model_inputs_bapc.csv")
if (is.na(input_scn))  stop("找不到 model_inputs_scenario_ADOD_metabolic.csv")

cat("[input] bapc =", input_bapc, "\n")
cat("[input] scn  =", input_scn,  "\n\n")

bapc <- read.csv(input_bapc, check.names = FALSE, stringsAsFactors = FALSE)
scn  <- read.csv(input_scn,  check.names = FALSE, stringsAsFactors = FALSE)

# ---- 配置 ----
ADOD  <- "Alzheimer's disease and other dementias"
DALYS <- "DALYs (Disability-Adjusted Life Years)"
RISKS <- c("Metabolic risks", "High fasting plasma glucose", "High body-mass index")
HIST  <- 1990:2023
FUT   <- 2024:2050
FIT_YEARS <- 2000:2023   # 近 24 年窗口外推
NS    <- 1000L
SEXES <- c("Both", "Female", "Male")
SCENS <- c("natural", "halt", "red10", "red20")

# ADOD DALYs 总量数据(全年龄,后续按 metabolic PAF age 子集 inner-join)
tot <- bapc[bapc$cause == ADOD & bapc$measure == DALYS,
            c("sex", "age", "age_start", "year", "cases", "pop")]
names(tot)[names(tot) == "cases"] <- "tot_dalys"

# ========================================================================
# log-linear extrapolator + prediction SE(自然尺度均值 + log 尺度 SE)
# ========================================================================
loglin <- function(years, vals) {
  years <- as.numeric(years); vals <- as.numeric(vals)
  m <- vals > 0 & !is.na(vals)
  if (sum(m) < 3) {
    v <- if (any(m)) tail(vals[m], 1) else 0
    return(list(mean_fn = function(y) rep(v, length(y)),
                se_fn   = function(y) rep(0, length(y))))
  }
  yr_m <- years[m]; v_log <- log(vals[m])
  coefs <- coef(lm(v_log ~ yr_m))
  b0 <- unname(coefs[1]); b1 <- unname(coefs[2])
  fitted_v <- b0 + b1 * yr_m
  resid <- v_log - fitted_v
  dof   <- max(sum(m) - 2L, 1L)
  sigma <- sqrt(sum(resid^2) / dof)
  xbar  <- mean(yr_m)
  sxx   <- sum((yr_m - xbar)^2)
  n     <- sum(m)
  list(
    mean_fn = function(y) exp(b0 + b1 * as.numeric(y)),
    se_fn   = function(y) {
      if (sxx <= 0) return(rep(0, length(y)))
      sigma * sqrt(1 + 1 / n + (as.numeric(y) - xbar)^2 / sxx)
    }
  )
}

# ========================================================================
# logit-linear extrapolator(PAF 取值 [0,1] → logit 后线性外推)
# ========================================================================
logit_fit <- function(years, paf_vals) {
  years <- as.numeric(years)
  p <- pmin(pmax(as.numeric(paf_vals), 1e-6), 1 - 1e-6)
  if (length(p) < 3) {
    zc <- if (length(p)) log(p[length(p)] / (1 - p[length(p)])) else -13.8
    return(list(mean_fn = function(y) rep(zc, length(y)),
                se_fn   = function(y) rep(0, length(y))))
  }
  z <- log(p / (1 - p))
  coefs <- coef(lm(z ~ years))
  b0 <- unname(coefs[1]); b1 <- unname(coefs[2])
  resid <- z - (b0 + b1 * years)
  dof   <- max(length(z) - 2L, 1L)
  sigma <- sqrt(sum(resid^2) / dof)
  xbar  <- mean(years)
  sxx   <- sum((years - xbar)^2)
  n     <- length(z)
  list(
    mean_fn = function(y) b0 + b1 * as.numeric(y),
    se_fn   = function(y) {
      if (sxx <= 0) return(rep(0, length(y)))
      sigma * sqrt(1 + 1 / n + (as.numeric(y) - xbar)^2 / sxx)
    }
  )
}

# ========================================================================
# 单个风险因素的情景投影
# ========================================================================
project_rei <- function(rei_name) {
  paf <- scn[scn$rei == rei_name & scn$measure == DALYS & scn$metric == "Percent",
             c("sex", "age", "year", "val")]
  names(paf)[names(paf) == "val"] <- "paf"
  ages_metab <- setdiff(unique(paf$age), c("Age-standardized", "All ages", "All Ages"))

  nfut    <- length(FUT)
  fut_arr <- as.numeric(FUT)
  tt      <- (fut_arr - 2023) / (2050 - 2023)   # 线性 ramp [0, 1]

  z_un <- rnorm(NS)   # 共享 unattr-trend 因子(跨 ages × sexes × years)
  z_pf <- rnorm(NS)   # 共享、与 z_un 独立的 PAF-trend 因子

  attr_draw  <- list(); attr_med <- list(); unattr_med <- list()
  for (sx in SEXES) {
    attr_draw[[sx]]  <- lapply(SCENS, function(s) matrix(0, nfut, NS))
    names(attr_draw[[sx]])  <- SCENS
    attr_med[[sx]]   <- lapply(SCENS, function(s) numeric(nfut))
    names(attr_med[[sx]])   <- SCENS
    unattr_med[[sx]] <- numeric(nfut)
  }
  obs_rows <- list()

  for (sex in SEXES) {
    for (age in ages_metab) {
      tot_sub <- tot[tot$sex == sex & tot$age == age & tot$year %in% HIST, ]
      paf_sub <- paf[paf$sex == sex & paf$age == age & paf$year %in% HIST, ]
      h <- merge(tot_sub, paf_sub, by = c("sex", "age", "year"))
      if (nrow(h) == 0) next
      h <- h[order(h$year), ]
      h$attr        <- h$tot_dalys * h$paf
      h$unattr      <- h$tot_dalys - h$attr
      h$unattr_rate <- h$unattr / h$pop

      fp <- tot[tot$sex == sex & tot$age == age & tot$year %in% FUT,
                c("year", "pop")]
      if (nrow(fp) == 0) next
      fp <- fp[order(fp$year), ]
      popf <- fp$pop

      fit_mask  <- h$year %in% FIT_YEARS
      yrs_fit   <- h$year[fit_mask]
      un_fit <- loglin(yrs_fit, h$unattr_rate[fit_mask])
      pl_fit <- logit_fit(yrs_fit, h$paf[fit_mask])
      paf_2023 <- tail(h$paf, 1)

      # ---- deterministic 投影 ----
      unattr_c  <- un_fit$mean_fn(fut_arr) * popf       # (nfut,)
      se_un_t   <- un_fit$se_fn(fut_arr)
      logit_c   <- pl_fit$mean_fn(fut_arr)
      se_pl_t   <- pl_fit$se_fn(fut_arr)

      # PAF cap:不超过 2× 当前水平,clip [1e-6, 0.95]
      paf_nat_c <- pmin(1 / (1 + exp(-logit_c)), 2 * paf_2023)
      paf_nat_c <- pmin(pmax(paf_nat_c, 1e-6), 0.95)

      paf_c <- list(
        natural = paf_nat_c,
        halt    = rep(paf_2023, nfut),
        red10   = paf_2023 * (1 - 0.10 * tt),
        red20   = paf_2023 * (1 - 0.20 * tt)
      )

      # ---- 观测年累加(obs_rows)----
      for (i in seq_len(nrow(h))) {
        obs_rows[[length(obs_rows) + 1L]] <- data.frame(
          sex = sex, year = h$year[i],
          tot = h$tot_dalys[i], attr = h$attr[i], unattr = h$unattr[i]
        )
      }
      unattr_med[[sex]] <- unattr_med[[sex]] + unattr_c

      # ---- MC draws(共享 z_un,z_pf;两者独立)----
      # (nfut × NS): un_draw_{j,s} = unattr_c_j × exp(se_un_t_j × z_un_s)
      un_draw <- outer(unattr_c, rep(1, NS)) *
                 exp(outer(se_un_t, z_un))
      logit_draw <- outer(logit_c, rep(1, NS)) +
                    outer(se_pl_t, z_pf)
      paf_nat_draw <- pmin(1 / (1 + exp(-logit_draw)), 2 * paf_2023)
      paf_nat_draw <- pmin(pmax(paf_nat_draw, 1e-6), 0.95)

      for (s in SCENS) {
        pc <- paf_c[[s]]                                        # (nfut,)
        attr_med[[sex]][[s]] <- attr_med[[sex]][[s]] + unattr_c * pc / (1 - pc)
        pdr <- if (s == "natural") paf_nat_draw else
               outer(pc, rep(1, NS))                            # (nfut × NS)
        attr_draw[[sex]][[s]] <- attr_draw[[sex]][[s]] +
                                 un_draw * pdr / (1 - pdr)
      }
    }
  }

  # ---- 汇总输出 ----
  rows <- list()
  if (length(obs_rows) > 0) {
    obs <- do.call(rbind, obs_rows)
    obs_agg <- obs %>%
      group_by(sex, year) %>%
      summarise(tot = sum(tot), attr = sum(attr), unattr = sum(unattr), .groups = "drop")
    for (i in seq_len(nrow(obs_agg))) {
      r <- obs_agg[i, ]
      rows[[length(rows) + 1L]] <- data.frame(
        rei = rei_name, scenario = "observed",
        sex = r$sex, year = as.integer(r$year),
        tot = r$tot, attr = r$attr, unattr = r$unattr,
        attr_lo = r$attr, attr_hi = r$attr
      )
    }
  }
  for (sex in SEXES) {
    for (s in SCENS) {
      med   <- attr_med[[sex]][[s]]
      lo    <- apply(attr_draw[[sex]][[s]], 1, function(x) unname(quantile(x, 0.025)))
      hi    <- apply(attr_draw[[sex]][[s]], 1, function(x) unname(quantile(x, 0.975)))
      tot_c <- unattr_med[[sex]] + med
      for (i in seq_along(FUT)) {
        rows[[length(rows) + 1L]] <- data.frame(
          rei = rei_name, scenario = s, sex = sex, year = as.integer(FUT[i]),
          tot = tot_c[i], attr = med[i], unattr = unattr_med[[sex]][i],
          attr_lo = lo[i], attr_hi = hi[i]
        )
      }
    }
  }
  agg <- do.call(rbind, rows)

  # avoidable = attr_natural - attr_scenario(per sex × year)
  nat <- agg[agg$scenario == "natural", c("sex", "year", "attr")]
  names(nat)[names(nat) == "attr"] <- "attr_natural"
  agg <- merge(agg, nat, by = c("sex", "year"), all.x = TRUE)
  agg$avoidable <- agg$attr_natural - agg$attr
  agg
}

# ========================================================================
# 主循环 + 输出
# ========================================================================
set.seed(42)
all_agg <- do.call(rbind, lapply(RISKS, project_rei))

out_dir <- file.path(proj_root, "分析结果")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_csv <- file.path(out_dir, "scenario_results_ADOD_metabolic_R.csv")
write.csv(all_agg, out_csv, row.names = FALSE, fileEncoding = "UTF-8")
cat("\n[output]", out_csv, " rows =", nrow(all_agg), "\n\n")

# ---- 控制台快速比对(2050,Both,3 rei × 4 scen)----
for (rei in RISKS) {
  cat(sprintf("=== %s (Both, 40+) ===\n", rei))
  o23 <- all_agg[all_agg$rei == rei & all_agg$sex == "Both" &
                 all_agg$year == 2023 & all_agg$scenario == "observed", ]
  if (nrow(o23) > 0) {
    cat(sprintf("  observed 2023 : attr=%8.1fk\n", o23$attr / 1e3))
  }
  for (s in SCENS) {
    b <- all_agg[all_agg$rei == rei & all_agg$sex == "Both" &
                 all_agg$year == 2050 & all_agg$scenario == s, ]
    if (nrow(b) > 0) {
      cat(sprintf("  2050 %-8s: attr=%7.1fk (%.0f-%.0fk)  avoidable=%7.1fk\n",
        s, b$attr / 1e3, b$attr_lo / 1e3, b$attr_hi / 1e3, b$avoidable / 1e3))
    }
  }
  cat("\n")
}

cat("[note] 95% UI = 1000 MC draws 的 2.5%-97.5% 分位数。\n")
cat("       attr / unattr / tot 是 deterministic 全 ages 求和 → 与 Python 严格一致。\n")
cat("       lo / hi 因 R / NumPy RNG 不同会有 stochastic 偏差(典型 < 3%)。\n")
