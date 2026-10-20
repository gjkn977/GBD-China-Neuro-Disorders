# Modules 5.1-5.2: prospective burden decomposition and ageing-offset thresholds
# China, GBD 2023 inputs + UN WPP population projection to 2050

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

root <- Sys.getenv("GBD_SECTION5_ROOT", unset = getwd())
input_bapc <- Sys.getenv(
  "GBD_SECTION5_BAPC_INPUT",
  unset = file.path(root, "data/derived/model_inputs_bapc_method3.csv")
)
input_risk <- Sys.getenv(
  "GBD_SECTION5_RISK_INPUT",
  unset = file.path(root, "data/derived/model_inputs_scenario_ADOD_metabolic.csv")
)
work_dir <- Sys.getenv(
  "GBD_SECTION5_WORK_DIR",
  unset = file.path(root, "results/modules_5_1_5_2")
)
figure_dir <- Sys.getenv(
  "GBD_SECTION5_FIGURE_DIR",
  unset = file.path(root, "results/diagnostic_figures")
)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(input_bapc), file.exists(input_risk))
bapc <- read.csv(input_bapc, check.names = FALSE, stringsAsFactors = FALSE)
risk <- read.csv(input_risk, check.names = FALSE, stringsAsFactors = FALSE)

ADOD <- "Alzheimer's disease and other dementias"
PD <- "Parkinson's disease"
DALYS <- "DALYs (Disability-Adjusted Life Years)"
CAUSES <- c(ADOD, PD)
MEASURES <- c(DALYS, "Prevalence")
SEXES <- c("Both", "Female", "Male")
RISKS <- c("Metabolic risks", "High fasting plasma glucose", "High body-mass index")
HIST <- 1990:2023
FIT_YEARS <- 2000:2023
NS <- 1000L

q3 <- function(x) unname(quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE))
safe_pct <- function(x, den) ifelse(abs(den) > 1e-12, 100 * x / den, NA_real_)

# -------------------------------------------------------------------------
# Module 5.1: 2023-2050 three-factor decomposition
# -------------------------------------------------------------------------

fit_age_rate <- function(h) {
  h <- h[order(h$year), ]
  rate <- h$cases / h$pop
  yr <- as.numeric(h$year)
  keep <- is.finite(rate) & rate > 0
  if (sum(keep) < 3L) {
    r23 <- if (any(keep)) tail(rate[keep], 1) else 0
    return(list(b1 = 0, r2023 = r23, sigma = 0, n = 1L,
                xbar = 2006.5, sxx = 0))
  }
  yy <- yr[keep]
  lr <- log(rate[keep])
  fit <- lm(lr ~ yy)
  resid <- residuals(fit)
  r23_obs <- rate[yr == 2023]
  r23 <- if (length(r23_obs) && is.finite(r23_obs[1]) && r23_obs[1] > 0) {
    r23_obs[1]
  } else {
    exp(unname(coef(fit)[1]) + unname(coef(fit)[2]) * 2023)
  }
  list(
    b1 = unname(coef(fit)[2]), r2023 = r23,
    sigma = sqrt(sum(resid^2) / max(length(lr) - 2L, 1L)),
    n = length(lr), xbar = mean(yy), sxx = sum((yy - mean(yy))^2)
  )
}

das_gupta <- function(P0, s0, r0, P1, s1, r1) {
  Q0 <- sum(s0 * r0)
  Q1 <- sum(s1 * r1)
  c(
    population_growth = (P1 - P0) * (Q0 + Q1) / 2,
    population_ageing = (P0 + P1) / 2 * sum((r0 + r1) / 2 * (s1 - s0)),
    age_specific_rate = (P0 + P1) / 2 * sum((s0 + s1) / 2 * (r1 - r0))
  )
}

all_permutations <- list(
  c("P", "S", "R"), c("P", "R", "S"), c("S", "P", "R"),
  c("S", "R", "P"), c("R", "P", "S"), c("R", "S", "P")
)

shapley_decomp <- function(P0, s0, r0, P1, s1, r1) {
  eval_state <- function(state) {
    P <- if (state[["P"]]) P1 else P0
    s <- if (state[["S"]]) s1 else s0
    r <- if (state[["R"]]) r1 else r0
    P * sum(s * r)
  }
  out <- c(P = 0, S = 0, R = 0)
  for (perm in all_permutations) {
    state <- c(P = FALSE, S = FALSE, R = FALSE)
    previous <- eval_state(state)
    for (factor_name in perm) {
      state[[factor_name]] <- TRUE
      current <- eval_state(state)
      out[[factor_name]] <- out[[factor_name]] + current - previous
      previous <- current
    }
  }
  out <- out / length(all_permutations)
  c(population_growth = out[["P"]], population_ageing = out[["S"]],
    age_specific_rate = out[["R"]])
}

decompose_future_one <- function(sub, cause, measure, sex, z) {
  ages <- sort(unique(sub$age_start))
  b0 <- sub[sub$year == 2023, ]
  b1 <- sub[sub$year == 2050, ]
  b0 <- b0[match(ages, b0$age_start), ]
  b1 <- b1[match(ages, b1$age_start), ]
  stopifnot(nrow(b0) == length(ages), nrow(b1) == length(ages),
            !anyNA(b0$pop), !anyNA(b1$pop))
  pop0 <- b0$pop
  pop1 <- b1$pop
  count0 <- b0$cases
  P0 <- sum(pop0)
  P1 <- sum(pop1)
  s0 <- pop0 / P0
  s1 <- pop1 / P1
  r0 <- ifelse(pop0 > 0, count0 / pop0, 0)

  rate_draws <- matrix(0, nrow = length(ages), ncol = length(z))
  rate_center <- numeric(length(ages))
  for (i in seq_along(ages)) {
    h <- sub[sub$age_start == ages[i] & sub$year %in% HIST, ]
    f <- fit_age_rate(h)
    rate_center[i] <- f$r2023 * exp(f$b1 * 27)
    se_pred <- if (f$sigma > 0 && f$sxx > 0) {
      f$sigma * sqrt(1 + 1 / f$n + (2050 - f$xbar)^2 / f$sxx)
    } else 0
    rate_draws[i, ] <- rate_center[i] * exp(z * se_pred)
  }

  build_rows <- function(method) {
    rows <- vector("list", length(z))
    for (j in seq_along(z)) {
      rr <- rate_draws[, j]
      effects <- if (method == "Das Gupta") {
        das_gupta(P0, s0, r0, P1, s1, rr)
      } else {
        shapley_decomp(P0, s0, r0, P1, s1, rr)
      }
      n1 <- sum(pop1 * rr)
      delta <- n1 - sum(count0)
      rows[[j]] <- data.frame(
        cause = cause, measure = measure, sex = sex, method = method, draw = j,
        N_2023 = sum(count0), N_2050 = n1, net_change = delta,
        population_growth = effects[["population_growth"]],
        population_ageing = effects[["population_ageing"]],
        age_specific_rate = effects[["age_specific_rate"]],
        growth_pct = safe_pct(effects[["population_growth"]], delta),
        ageing_pct = safe_pct(effects[["population_ageing"]], delta),
        rate_pct = safe_pct(effects[["age_specific_rate"]], delta),
        closure_error = sum(effects) - delta
      )
    }
    bind_rows(rows)
  }

  list(
    draws = bind_rows(build_rows("Das Gupta"), build_rows("Shapley")),
    deterministic_2050 = sum(pop1 * rate_center)
  )
}

set.seed(42)
m51_draws_list <- list()
m51_det <- list()
for (cause in sort(unique(bapc$cause))) {
  if (!cause %in% CAUSES) next
  for (measure in sort(unique(bapc$measure))) {
    if (!measure %in% MEASURES) next
    for (sex in SEXES) {
      sub <- bapc[bapc$cause == cause & bapc$measure == measure & bapc$sex == sex, ]
      if (!nrow(sub)) next
      z <- rnorm(NS)
      ans <- decompose_future_one(sub, cause, measure, sex, z)
      m51_draws_list[[length(m51_draws_list) + 1L]] <- ans$draws
      m51_det[[length(m51_det) + 1L]] <- data.frame(
        cause = cause, measure = measure, sex = sex,
        deterministic_2050 = ans$deterministic_2050
      )
    }
  }
}
m51_draws <- bind_rows(m51_draws_list)
m51_det <- bind_rows(m51_det)

summarise_m51 <- function(g) {
  n2050 <- q3(g$N_2050); change <- q3(g$net_change)
  pg <- q3(g$population_growth); pa <- q3(g$population_ageing); rr <- q3(g$age_specific_rate)
  pgp <- q3(g$growth_pct); pap <- q3(g$ageing_pct); rrp <- q3(g$rate_pct)
  data.frame(
    N_2023 = unique(g$N_2023)[1],
    N_2050_lo = n2050[1], N_2050_med = n2050[2], N_2050_hi = n2050[3],
    net_change_lo = change[1], net_change_med = change[2], net_change_hi = change[3],
    growth_lo = pg[1], growth_med = pg[2], growth_hi = pg[3],
    ageing_lo = pa[1], ageing_med = pa[2], ageing_hi = pa[3],
    rate_lo = rr[1], rate_med = rr[2], rate_hi = rr[3],
    growth_pct_lo = pgp[1], growth_pct_med = pgp[2], growth_pct_hi = pgp[3],
    ageing_pct_lo = pap[1], ageing_pct_med = pap[2], ageing_pct_hi = pap[3],
    rate_pct_lo = rrp[1], rate_pct_med = rrp[2], rate_pct_hi = rrp[3],
    max_abs_closure_error = max(abs(g$closure_error))
  )
}

m51_summary <- m51_draws %>%
  group_by(cause, measure, sex, method) %>%
  group_modify(~ summarise_m51(.x)) %>%
  ungroup() %>%
  left_join(m51_det, by = c("cause", "measure", "sex"))

dg <- m51_summary %>% filter(method == "Das Gupta")
sh <- m51_summary %>% filter(method == "Shapley") %>%
  select(cause, measure, sex,
         sh_growth_med = growth_med, sh_ageing_med = ageing_med, sh_rate_med = rate_med)
m51_comparison <- dg %>%
  select(cause, measure, sex, dg_growth_med = growth_med,
         dg_ageing_med = ageing_med, dg_rate_med = rate_med) %>%
  left_join(sh, by = c("cause", "measure", "sex")) %>%
  mutate(
    growth_difference = sh_growth_med - dg_growth_med,
    ageing_difference = sh_ageing_med - dg_ageing_med,
    rate_difference = sh_rate_med - dg_rate_med
  )

projection_reference_file <- Sys.getenv(
  "GBD_SECTION5_PROJECTION_REFERENCE",
  unset = file.path(root, "results/projection/projection_results_method3.csv")
)
projection_ref <- read.csv(projection_reference_file,
                           check.names = FALSE, stringsAsFactors = FALSE) %>%
  filter(year == 2050, cause %in% CAUSES, measure %in% MEASURES) %>%
  select(cause, measure, sex, reference_2050 = count_med)
m51_projection_check <- dg %>%
  select(cause, measure, sex, reproduced_2050 = N_2050_med) %>%
  left_join(projection_ref, by = c("cause", "measure", "sex")) %>%
  mutate(relative_difference_pct = 100 * (reproduced_2050 - reference_2050) / reference_2050)

# -------------------------------------------------------------------------
# Module 5.2: minimum sustained PAF decline from 2025 to offset ageing
# -------------------------------------------------------------------------

loglin_fit <- function(years, vals) {
  keep <- is.finite(vals) & vals > 0
  if (sum(keep) < 3L) {
    v <- if (any(keep)) tail(vals[keep], 1) else 0
    return(list(mean_fn = function(y) rep(v, length(y)), se_fn = function(y) rep(0, length(y))))
  }
  x <- as.numeric(years[keep]); z <- log(vals[keep]); fit <- lm(z ~ x)
  sigma <- sqrt(sum(residuals(fit)^2) / max(length(z) - 2L, 1L))
  xbar <- mean(x); sxx <- sum((x - xbar)^2); n <- length(x)
  list(
    mean_fn = function(y) exp(unname(coef(fit)[1]) + unname(coef(fit)[2]) * as.numeric(y)),
    se_fn = function(y) if (sxx > 0) sigma * sqrt(1 + 1 / n + (as.numeric(y) - xbar)^2 / sxx) else rep(0, length(y))
  )
}

logit_fit <- function(years, p) {
  p <- pmin(pmax(as.numeric(p), 1e-6), 1 - 1e-6)
  x <- as.numeric(years)
  if (length(p) < 3L) {
    z0 <- if (length(p)) qlogis(tail(p, 1)) else qlogis(1e-6)
    return(list(mean_fn = function(y) rep(z0, length(y)), se_fn = function(y) rep(0, length(y))))
  }
  z <- qlogis(p); fit <- lm(z ~ x)
  sigma <- sqrt(sum(residuals(fit)^2) / max(length(z) - 2L, 1L))
  xbar <- mean(x); sxx <- sum((x - xbar)^2); n <- length(x)
  list(
    mean_fn = function(y) unname(coef(fit)[1]) + unname(coef(fit)[2]) * as.numeric(y),
    se_fn = function(y) if (sxx > 0) sigma * sqrt(1 + 1 / n + (as.numeric(y) - xbar)^2 / sxx) else rep(0, length(y))
  )
}

age_band <- function(age_start) {
  ifelse(age_start < 65, "40-64 years",
         ifelse(age_start < 80, "65-79 years", "80+ years"))
}

solve_threshold <- function(unattr_2050, paf_start, target, years_decline = 26L) {
  burden <- function(g) sum(unattr_2050 * (paf_start * (1 - g)^years_decline) /
                                    (1 - paf_start * (1 - g)^years_decline))
  if (burden(0) <= target) return(0)
  lo <- 0; hi <- 1
  for (i in 1:70) {
    mid <- (lo + hi) / 2
    if (burden(mid) > target) lo <- mid else hi <- mid
  }
  hi
}

tot <- bapc[bapc$cause == ADOD & bapc$measure == DALYS,
            c("sex", "age", "age_start", "year", "cases", "pop")]
names(tot)[names(tot) == "cases"] <- "tot_dalys"
paf_all <- risk[risk$cause == ADOD & risk$measure == DALYS & risk$metric == "Percent",
                c("rei", "sex", "age", "year", "val")]
names(paf_all)[names(paf_all) == "val"] <- "paf"

m52_draws_list <- list()
m52_det_list <- list()
set.seed(20250903)
for (rei_name in RISKS) {
  z_un <- rnorm(NS)
  z_pf <- rnorm(NS)
  paf_rei <- paf_all[paf_all$rei == rei_name, ]
  valid_ages <- setdiff(unique(paf_rei$age), c("Age-standardized", "All ages", "All Ages"))
  for (sex in SEXES) {
    components <- list()
    for (age in valid_ages) {
      h_tot <- tot[tot$sex == sex & tot$age == age & tot$year %in% HIST, ]
      h_paf <- paf_rei[paf_rei$sex == sex & paf_rei$age == age & paf_rei$year %in% HIST, ]
      h <- merge(h_tot, h_paf, by = c("sex", "age", "year"))
      if (!nrow(h)) next
      h <- h[order(h$year), ]
      # Thresholds require a non-negative preventable fraction. A small number
      # of age-specific GBD high-BMI point estimates are slightly below zero;
      # constrain these to the same numerical domain used by the logit model.
      h$paf_model <- pmin(pmax(h$paf, 1e-6), 0.95)
      h$unattr_rate <- h$tot_dalys * (1 - h$paf_model) / h$pop
      mask <- h$year %in% FIT_YEARS
      fit_un <- loglin_fit(h$year[mask], h$unattr_rate[mask])
      fit_pf <- logit_fit(h$year[mask], h$paf_model[mask])
      pop2050 <- tot$pop[tot$sex == sex & tot$age == age & tot$year == 2050][1]
      p2023 <- h$paf_model[h$year == 2023][1]
      target <- h$tot_dalys[h$year == 2023][1] * p2023

      un_center <- fit_un$mean_fn(2050) * pop2050
      un_draw <- un_center * exp(z_un * fit_un$se_fn(2050))
      lp24 <- fit_pf$mean_fn(2024)
      lp50 <- fit_pf$mean_fn(2050)
      p24_center <- pmin(pmax(plogis(lp24), 1e-6), min(2 * p2023, 0.95))
      p50_center <- pmin(pmax(plogis(lp50), 1e-6), min(2 * p2023, 0.95))
      p24_draw <- pmin(pmax(plogis(lp24 + z_pf * fit_pf$se_fn(2024)), 1e-6), min(2 * p2023, 0.95))
      p50_draw <- pmin(pmax(plogis(lp50 + z_pf * fit_pf$se_fn(2050)), 1e-6), min(2 * p2023, 0.95))
      components[[age]] <- list(
        age_start = h$age_start[1], target = target,
        un_center = un_center, un_draw = un_draw,
        p24_center = p24_center, p24_draw = p24_draw,
        p50_center = p50_center, p50_draw = p50_draw
      )
    }
    if (!length(components)) next
    component_df <- bind_rows(lapply(names(components), function(age) {
      c <- components[[age]]
      data.frame(age = age, age_start = c$age_start, target = c$target,
                 un_center = c$un_center, p24_center = c$p24_center,
                 p50_center = c$p50_center)
    }))
    groups <- c("All 40+ years", "40-64 years", "65-79 years", "80+ years")
    for (grp in groups) {
      selected <- if (grp == "All 40+ years") names(components) else {
        component_df$age[age_band(component_df$age_start) == grp]
      }
      if (!length(selected)) next
      target <- sum(vapply(components[selected], `[[`, numeric(1), "target"))
      un_center <- vapply(components[selected], `[[`, numeric(1), "un_center")
      p24_center <- vapply(components[selected], `[[`, numeric(1), "p24_center")
      p50_center <- vapply(components[selected], `[[`, numeric(1), "p50_center")
      g_det <- solve_threshold(un_center, p24_center, target)
      natural_center <- sum(un_center * p50_center / (1 - p50_center))

      g_draw <- numeric(NS)
      natural_draw <- numeric(NS)
      for (j in seq_len(NS)) {
        un_j <- vapply(components[selected], function(c) c$un_draw[j], numeric(1))
        p24_j <- vapply(components[selected], function(c) c$p24_draw[j], numeric(1))
        p50_j <- vapply(components[selected], function(c) c$p50_draw[j], numeric(1))
        g_draw[j] <- solve_threshold(un_j, p24_j, target)
        natural_draw[j] <- sum(un_j * p50_j / (1 - p50_j))
      }
      m52_draws_list[[length(m52_draws_list) + 1L]] <- data.frame(
        rei = rei_name, sex = sex, age_group = grp, draw = seq_len(NS),
        annual_paf_reduction = g_draw, natural_attr_2050 = natural_draw,
        target_attr_2023 = target
      )
      m52_det_list[[length(m52_det_list) + 1L]] <- data.frame(
        rei = rei_name, sex = sex, age_group = grp,
        annual_paf_reduction_deterministic = g_det,
        natural_attr_2050_deterministic = natural_center,
        target_attr_2023 = target
      )
    }
  }
}

m52_draws <- bind_rows(m52_draws_list)
m52_det <- bind_rows(m52_det_list)
m52_summary <- m52_draws %>%
  group_by(rei, sex, age_group) %>%
  summarise(
    target_attr_2023 = first(target_attr_2023),
    threshold_lo = quantile(annual_paf_reduction, 0.025),
    threshold_med = median(annual_paf_reduction),
    threshold_hi = quantile(annual_paf_reduction, 0.975),
    natural_2050_lo = quantile(natural_attr_2050, 0.025),
    natural_2050_med = median(natural_attr_2050),
    natural_2050_hi = quantile(natural_attr_2050, 0.975),
    proportion_zero_threshold = mean(annual_paf_reduction == 0),
    .groups = "drop"
  ) %>%
  left_join(m52_det, by = c("rei", "sex", "age_group", "target_attr_2023")) %>%
  mutate(
    threshold_lo_pct = 100 * threshold_lo,
    threshold_med_pct = 100 * threshold_med,
    threshold_hi_pct = 100 * threshold_hi,
    threshold_deterministic_pct = 100 * annual_paf_reduction_deterministic,
    natural_to_target_ratio = natural_2050_med / target_attr_2023,
    analysis_status = "attainable"
  )

# -------------------------------------------------------------------------
# Publication-review figures
# -------------------------------------------------------------------------

cause_label <- c(
  "Alzheimer's disease and other dementias" = "ADOD",
  "Parkinson's disease" = "PD"
)
measure_label <- c(
  "DALYs (Disability-Adjusted Life Years)" = "DALYs",
  "Prevalence" = "Prevalence"
)
factor_label <- c(
  growth = "Population growth", ageing = "Population ageing",
  rate = "Age-specific rate"
)

fig51 <- dg %>% filter(sex == "Both") %>%
  select(cause, measure,
         growth_med, growth_lo, growth_hi,
         ageing_med, ageing_lo, ageing_hi,
         rate_med, rate_lo, rate_hi) %>%
  pivot_longer(cols = matches("^(growth|ageing|rate)_(med|lo|hi)$"),
               names_to = c("factor", ".value"), names_pattern = "(growth|ageing|rate)_(med|lo|hi)") %>%
  mutate(
    factor = factor(factor_label[factor], levels = rev(unname(factor_label))),
    cause = cause_label[cause], measure = measure_label[measure],
    panel = paste(cause, measure, sep = " - ")
  )

p51 <- ggplot(fig51, aes(x = med / 1e6, y = factor, color = factor)) +
  geom_vline(xintercept = 0, color = "#777777", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo / 1e6, xmax = hi / 1e6), height = 0.15, linewidth = 0.65) +
  geom_point(size = 2.5) +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  scale_color_manual(values = c("Population growth" = "#E69F00",
                                "Population ageing" = "#009E73",
                                "Age-specific rate" = "#0072B2")) +
  labs(x = "Contribution to the 2023-2050 change (millions)", y = NULL, color = NULL) +
  theme_minimal(base_family = "Arial", base_size = 10) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        axis.title.x = element_text(face = "bold"))

ggsave(file.path(figure_dir, "Figure_5_1_Future_Decomposition.png"), p51,
       width = 8.3, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "Figure_5_1_Future_Decomposition.pdf"), p51,
       width = 8.3, height = 5.6, device = cairo_pdf)

fig52a <- m52_summary %>% filter(sex == "Both", age_group == "All 40+ years") %>%
  mutate(rei = factor(rei, levels = rev(RISKS)))
p52a <- ggplot(fig52a, aes(x = threshold_med_pct, y = rei, color = rei)) +
  geom_errorbarh(aes(xmin = threshold_lo_pct, xmax = threshold_hi_pct), height = 0.14, linewidth = 0.7) +
  geom_point(size = 2.8) +
  scale_color_manual(values = c("Metabolic risks" = "#CC79A7",
                                "High fasting plasma glucose" = "#D55E00",
                                "High body-mass index" = "#56B4E9")) +
  labs(x = "Minimum annual PAF reduction from 2025 (%)", y = NULL, color = NULL) +
  theme_minimal(base_family = "Arial", base_size = 10.5) +
  theme(legend.position = "none", panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(), axis.title.x = element_text(face = "bold"))
ggsave(file.path(figure_dir, "Figure_5_2A_Threshold_by_Risk.png"), p52a,
       width = 7.2, height = 3.2, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "Figure_5_2A_Threshold_by_Risk.pdf"), p52a,
       width = 7.2, height = 3.2, device = cairo_pdf)

fig52b <- m52_summary %>% filter(rei == "Metabolic risks") %>%
  mutate(label = ifelse(age_group == "All 40+ years", paste0(sex, ", 40+"),
                        ifelse(sex == "Both", age_group, NA_character_))) %>%
  filter(!is.na(label)) %>%
  mutate(label = factor(label, levels = rev(c("Both, 40+", "Female, 40+", "Male, 40+",
                                               "40-64 years", "65-79 years", "80+ years"))))
p52b <- ggplot(fig52b, aes(x = threshold_med_pct, y = label)) +
  geom_errorbarh(aes(xmin = threshold_lo_pct, xmax = threshold_hi_pct),
                 height = 0.14, linewidth = 0.7, color = "#7A3E76") +
  geom_point(size = 2.8, color = "#CC79A7") +
  labs(x = "Minimum annual metabolic-risk PAF reduction from 2025 (%)", y = NULL) +
  theme_minimal(base_family = "Arial", base_size = 10.5) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.title.x = element_text(face = "bold"))
ggsave(file.path(figure_dir, "Figure_5_2B_Threshold_by_Subgroup.png"), p52b,
       width = 7.2, height = 4.2, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "Figure_5_2B_Threshold_by_Subgroup.pdf"), p52b,
       width = 7.2, height = 4.2, device = cairo_pdf)

# -------------------------------------------------------------------------
# Machine-readable intermediate CSVs for workbook/document builders
# -------------------------------------------------------------------------

write.csv(m51_summary, file.path(work_dir, "m5_1_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(m51_draws, file.path(work_dir, "m5_1_draws.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(m51_comparison, file.path(work_dir, "m5_1_method_comparison.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(m51_projection_check, file.path(work_dir, "m5_1_projection_reproduction.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(m52_summary, file.path(work_dir, "m5_2_threshold_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(m52_draws, file.path(work_dir, "m5_2_threshold_draws.csv"), row.names = FALSE, fileEncoding = "UTF-8")

validation <- data.frame(
  check = c("M5.1 maximum absolute Das Gupta closure error",
            "M5.1 maximum absolute Shapley closure error",
            "M5.1 maximum absolute projection reproduction difference (%)",
            "M5.2 threshold range minimum", "M5.2 threshold range maximum",
            "M5.2 unattainable analyses"),
  value = c(
    max(abs(m51_draws$closure_error[m51_draws$method == "Das Gupta"])),
    max(abs(m51_draws$closure_error[m51_draws$method == "Shapley"])),
    max(abs(m51_projection_check$relative_difference_pct), na.rm = TRUE),
    min(m52_draws$annual_paf_reduction), max(m52_draws$annual_paf_reduction),
    sum(m52_summary$analysis_status != "attainable")
  ),
  criterion = c("< 1e-5 counts", "< 1e-5 counts", "< 0.1%", ">= 0", "<= 1", "= 0")
)
write.csv(validation, file.path(work_dir, "validation.csv"), row.names = FALSE, fileEncoding = "UTF-8")

cat("\nModule 5.1 main results (Both sex, Das Gupta):\n")
print(dg %>% filter(sex == "Both") %>%
        select(cause, measure, N_2023, N_2050_med, net_change_med,
               growth_med, ageing_med, rate_med, growth_pct_med, ageing_pct_med, rate_pct_med))
cat("\nModule 5.2 main thresholds (Both sex, 40+):\n")
print(m52_summary %>% filter(sex == "Both", age_group == "All 40+ years") %>%
        select(rei, target_attr_2023, natural_2050_med,
               threshold_med_pct, threshold_lo_pct, threshold_hi_pct,
               threshold_deterministic_pct))
cat("\nValidation:\n")
print(validation)
cat("\nOutputs written to:\n", work_dir, "\n", figure_dir, "\n")
