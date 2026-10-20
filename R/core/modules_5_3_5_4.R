# Modules 5.3-5.4: delayed-action costs and cumulative burden
# China, GBD 2023 inputs + UN WPP population projection to 2050

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(grid)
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
m52_dir <- Sys.getenv(
  "GBD_SECTION5_M52_DIR",
  unset = file.path(root, "results/modules_5_1_5_2")
)
work_dir <- Sys.getenv(
  "GBD_SECTION5_WORK_DIR_53_54",
  unset = file.path(root, "results/modules_5_3_5_4")
)
figure_dir <- Sys.getenv(
  "GBD_SECTION5_FIGURE_DIR",
  unset = file.path(root, "results/diagnostic_figures")
)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(input_bapc), file.exists(input_risk))
m52_draw_path <- file.path(m52_dir, "m5_2_threshold_draws.csv")
stopifnot(file.exists(m52_draw_path))

bapc <- read.csv(input_bapc, check.names = FALSE, stringsAsFactors = FALSE)
risk <- read.csv(input_risk, check.names = FALSE, stringsAsFactors = FALSE)
m52_ref <- read.csv(m52_draw_path, check.names = FALSE, stringsAsFactors = FALSE)

ADOD <- "Alzheimer's disease and other dementias"
DALYS <- "DALYs (Disability-Adjusted Life Years)"
RISKS <- c("Metabolic risks", "High fasting plasma glucose", "High body-mass index")
SEXES <- c("Both", "Female", "Male")
AGE_GROUPS <- c("All 40+ years", "40-64 years", "65-79 years", "80+ years")
START_YEARS <- c(2025L, 2030L, 2035L, 2040L)
FUT <- 2024:2050
HIST <- 1990:2023
FIT_YEARS <- 2000:2023
NS <- 1000L

q3 <- function(x) unname(quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE))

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
  ifelse(age_start < 65, "40-64 years", ifelse(age_start < 80, "65-79 years", "80+ years"))
}

solve_threshold <- function(unattr_2050, paf_start, target, years_decline) {
  burden <- function(g) {
    p <- paf_start * (1 - g)^years_decline
    sum(unattr_2050 * p / (1 - p))
  }
  if (burden(0) <= target) return(0)
  if (burden(1) > target) return(NA_real_)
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

build_components <- function(rei_name, sex, z_un, z_pf) {
  paf_rei <- paf_all[paf_all$rei == rei_name & paf_all$sex == sex, ]
  valid_ages <- setdiff(unique(paf_rei$age), c("Age-standardized", "All ages", "All Ages"))
  components <- list()
  for (age in valid_ages) {
    h_tot <- tot[tot$sex == sex & tot$age == age & tot$year %in% HIST, ]
    h_paf <- paf_rei[paf_rei$age == age & paf_rei$year %in% HIST, ]
    h <- merge(h_tot, h_paf, by = c("sex", "age", "year"))
    if (!nrow(h)) next
    h <- h[order(h$year), ]
    h$paf_model <- pmin(pmax(h$paf, 1e-6), 0.95)
    h$unattr_rate <- h$tot_dalys * (1 - h$paf_model) / h$pop
    mask <- h$year %in% FIT_YEARS
    fit_un <- loglin_fit(h$year[mask], h$unattr_rate[mask])
    fit_pf <- logit_fit(h$year[mask], h$paf_model[mask])
    fp <- tot[tot$sex == sex & tot$age == age & tot$year %in% FUT, c("year", "pop")]
    fp <- fp[order(fp$year), ]
    if (!identical(as.integer(fp$year), as.integer(FUT))) stop("Incomplete future population for ", rei_name, ", ", sex, ", ", age)
    p2023 <- h$paf_model[h$year == 2023][1]
    target <- h$tot_dalys[h$year == 2023][1] * p2023
    un_center <- fit_un$mean_fn(FUT) * fp$pop
    un_draw <- outer(un_center, rep(1, NS)) * exp(outer(fit_un$se_fn(FUT), z_un))
    lp_center <- fit_pf$mean_fn(FUT)
    pnat_center <- pmin(pmax(plogis(lp_center), 1e-6), min(2 * p2023, 0.95))
    pnat_draw <- pmin(pmax(plogis(outer(lp_center, rep(1, NS)) + outer(fit_pf$se_fn(FUT), z_pf)), 1e-6), min(2 * p2023, 0.95))
    components[[age]] <- list(
      age = age,
      age_start = h$age_start[1],
      age_group = age_band(h$age_start[1]),
      target = target,
      p2023 = p2023,
      un_center = un_center,
      pnat_center = pnat_center,
      un_draw = un_draw,
      pnat_draw = pnat_draw
    )
  }
  components
}

select_components <- function(components, group) {
  if (group == "All 40+ years") return(components)
  components[vapply(components, function(x) x$age_group == group, logical(1))]
}

aggregate_natural <- function(components) {
  unattr <- matrix(0, nrow = length(FUT), ncol = NS)
  attr <- matrix(0, nrow = length(FUT), ncol = NS)
  for (comp in components) {
    unattr <- unattr + comp$un_draw
    attr <- attr + comp$un_draw * comp$pnat_draw / (1 - comp$pnat_draw)
  }
  list(unattr = unattr, attr = attr)
}

controlled_attr <- function(components, start_year, g) {
  out <- matrix(0, nrow = length(FUT), ncol = NS)
  before <- FUT < start_year
  after <- FUT >= start_year
  previous_index <- match(start_year - 1L, FUT)
  if (is.na(previous_index)) stop("Start year lacks previous-year PAF")
  powers <- FUT[after] - start_year + 1L
  decay <- outer(powers, 1 - g, function(power, base) base^power)
  for (comp in components) {
    if (any(before)) {
      p_before <- comp$pnat_draw[before, , drop = FALSE]
      out[before, ] <- out[before, ] + comp$un_draw[before, , drop = FALSE] * p_before / (1 - p_before)
    }
    p_base <- comp$pnat_draw[previous_index, ]
    p_after <- outer(rep(1, length(powers)), p_base) * decay
    # A risk-control counterfactual must not replace an already more favourable
    # natural PAF with a higher value. This envelope is material only in draws
    # or strata whose projected natural PAF is already declining.
    p_after <- pmin(p_after, comp$pnat_draw[after, , drop = FALSE])
    out[after, ] <- out[after, ] + comp$un_draw[after, , drop = FALSE] * p_after / (1 - p_after)
  }
  out
}

legacy_attr <- function(components, scenario) {
  out <- matrix(0, nrow = length(FUT), ncol = NS)
  tt <- (FUT - 2023) / (2050 - 2023)
  for (comp in components) {
    p <- switch(
      scenario,
      halt = rep(comp$p2023, length(FUT)),
      red10 = comp$p2023 * (1 - 0.10 * tt),
      red20 = comp$p2023 * (1 - 0.20 * tt),
      stop("Unknown legacy scenario")
    )
    pmat <- pmin(outer(p, rep(1, NS)), comp$pnat_draw)
    out <- out + comp$un_draw * pmat / (1 - pmat)
  }
  out
}

get_reference_threshold <- function(rei_name, sex, group) {
  z <- m52_ref[m52_ref$rei == rei_name & m52_ref$sex == sex & m52_ref$age_group == group, ]
  z <- z[order(z$draw), ]
  if (nrow(z) != NS || !identical(as.integer(z$draw), seq_len(NS))) stop("Missing Module 5.2 thresholds")
  z$annual_paf_reduction
}

solve_equal_target <- function(components, start_year, target) {
  prev_idx <- match(start_year - 1L, FUT)
  y2050 <- match(2050L, FUT)
  n_decline <- 2050L - start_year + 1L
  g <- numeric(NS)
  for (j in seq_len(NS)) {
    un_j <- vapply(components, function(x) x$un_draw[y2050, j], numeric(1))
    p_j <- vapply(components, function(x) x$pnat_draw[prev_idx, j], numeric(1))
    p_nat_j <- vapply(components, function(x) x$pnat_draw[y2050, j], numeric(1))
    burden <- function(rate) {
      p <- pmin(p_nat_j, p_j * (1 - rate)^n_decline)
      sum(un_j * p / (1 - p))
    }
    if (burden(0) <= target) {
      g[j] <- 0
    } else {
      lo <- 0; hi <- 1
      for (i in 1:70) {
        mid <- (lo + hi) / 2
        if (burden(mid) > target) lo <- mid else hi <- mid
      }
      g[j] <- hi
    }
  }
  g
}

delay_rows <- list()
cumulative_rows <- list()
annual_rows <- list()
components_by_key <- list()

set.seed(20250903)
for (rei_name in RISKS) {
  z_un <- rnorm(NS)
  z_pf <- rnorm(NS)
  for (sex in SEXES) {
    components <- build_components(rei_name, sex, z_un, z_pf)
    components_by_key[[paste(rei_name, sex, sep = "||")]] <- components
    for (group in AGE_GROUPS) {
      selected <- select_components(components, group)
      if (!length(selected)) next
      target <- sum(vapply(selected, `[[`, numeric(1), "target"))
      natural <- aggregate_natural(selected)
      natural_cum_attr <- colSums(natural$attr)
      natural_cum_total <- colSums(natural$unattr + natural$attr)
      g2025 <- get_reference_threshold(rei_name, sex, group)

      # Module 5.3: same intensity and same 2050 target.
      for (comparison in c("same_intensity", "same_2050_target")) {
        for (start_year in START_YEARS) {
          g <- if (comparison == "same_intensity") g2025 else solve_equal_target(selected, start_year, target)
          attr_control <- controlled_attr(selected, start_year, g)
          cumulative_avoidable <- colSums(natural$attr - attr_control)
          avoidable_2050 <- natural$attr[match(2050L, FUT), ] - attr_control[match(2050L, FUT), ]
          controlled_2050 <- attr_control[match(2050L, FUT), ]
          delay_rows[[length(delay_rows) + 1L]] <- data.frame(
            rei = rei_name, sex = sex, age_group = group,
            comparison = comparison, start_year = start_year, draw = seq_len(NS),
            annual_paf_reduction = g,
            cumulative_avoidable = cumulative_avoidable,
            avoidable_2050 = avoidable_2050,
            controlled_attr_2050 = controlled_2050,
            target_attr_2023 = target
          )
        }
      }

      # Module 5.4: cumulative burden under the main threshold and legacy scenarios.
      scenario_mats <- list(
        natural = natural$attr,
        threshold_2025 = controlled_attr(selected, 2025L, g2025),
        halt = legacy_attr(selected, "halt"),
        red10 = legacy_attr(selected, "red10"),
        red20 = legacy_attr(selected, "red20")
      )
      for (scenario in names(scenario_mats)) {
        attr_s <- scenario_mats[[scenario]]
        avoidable <- natural$attr - attr_s
        cumulative_rows[[length(cumulative_rows) + 1L]] <- data.frame(
          rei = rei_name, sex = sex, age_group = group, scenario = scenario,
          draw = seq_len(NS),
          cumulative_total = colSums(natural$unattr + attr_s),
          cumulative_attributable = colSums(attr_s),
          cumulative_avoidable = colSums(avoidable),
          natural_cumulative_total = natural_cum_total,
          natural_cumulative_attributable = natural_cum_attr
        )
        for (i in seq_along(FUT)) {
          qa <- q3(attr_s[i, ])
          qt <- q3((natural$unattr + attr_s)[i, ])
          qv <- q3(avoidable[i, ])
          annual_rows[[length(annual_rows) + 1L]] <- data.frame(
            rei = rei_name, sex = sex, age_group = group, scenario = scenario, year = FUT[i],
            total_lo = qt[1], total_med = qt[2], total_hi = qt[3],
            attributable_lo = qa[1], attributable_med = qa[2], attributable_hi = qa[3],
            avoidable_lo = qv[1], avoidable_med = qv[2], avoidable_hi = qv[3]
          )
        }
      }
    }
  }
}

delay_draws <- bind_rows(delay_rows) %>%
  group_by(rei, sex, age_group, comparison, draw) %>%
  arrange(start_year, .by_group = TRUE) %>%
  mutate(
    cumulative_avoidable_2025 = cumulative_avoidable[start_year == 2025],
    delay_cost = cumulative_avoidable_2025 - cumulative_avoidable,
    delay_cost_2050 = avoidable_2050[start_year == 2025] - avoidable_2050,
    loss_fraction = ifelse(abs(cumulative_avoidable_2025) > 1e-12,
                           delay_cost / cumulative_avoidable_2025, NA_real_),
    incremental_5y_delay_cost = delay_cost - lag(delay_cost, default = 0)
  ) %>%
  ungroup()

delay_summary <- delay_draws %>%
  group_by(rei, sex, age_group, comparison, start_year) %>%
  summarise(
    annual_reduction_lo = quantile(annual_paf_reduction, 0.025, na.rm = TRUE),
    annual_reduction_med = median(annual_paf_reduction, na.rm = TRUE),
    annual_reduction_hi = quantile(annual_paf_reduction, 0.975, na.rm = TRUE),
    cumulative_avoidable_lo = quantile(cumulative_avoidable, 0.025, na.rm = TRUE),
    cumulative_avoidable_med = median(cumulative_avoidable, na.rm = TRUE),
    cumulative_avoidable_hi = quantile(cumulative_avoidable, 0.975, na.rm = TRUE),
    delay_cost_lo = quantile(delay_cost, 0.025, na.rm = TRUE),
    delay_cost_med = median(delay_cost, na.rm = TRUE),
    delay_cost_hi = quantile(delay_cost, 0.975, na.rm = TRUE),
    delay_cost_2050_lo = quantile(delay_cost_2050, 0.025, na.rm = TRUE),
    delay_cost_2050_med = median(delay_cost_2050, na.rm = TRUE),
    delay_cost_2050_hi = quantile(delay_cost_2050, 0.975, na.rm = TRUE),
    loss_fraction_lo = quantile(loss_fraction, 0.025, na.rm = TRUE),
    loss_fraction_med = median(loss_fraction, na.rm = TRUE),
    loss_fraction_hi = quantile(loss_fraction, 0.975, na.rm = TRUE),
    incremental_5y_cost_med = median(incremental_5y_delay_cost, na.rm = TRUE),
    target_residual_med = median(controlled_attr_2050 - target_attr_2023, na.rm = TRUE),
    attainable_probability = mean(is.finite(annual_paf_reduction)),
    .groups = "drop"
  ) %>%
  mutate(across(c(annual_reduction_lo, annual_reduction_med, annual_reduction_hi), ~100 * .x),
         across(c(loss_fraction_lo, loss_fraction_med, loss_fraction_hi), ~100 * .x))

cumulative_draws <- bind_rows(cumulative_rows)
cumulative_summary <- cumulative_draws %>%
  group_by(rei, sex, age_group, scenario) %>%
  summarise(
    cumulative_total_lo = quantile(cumulative_total, 0.025),
    cumulative_total_med = median(cumulative_total),
    cumulative_total_hi = quantile(cumulative_total, 0.975),
    cumulative_attributable_lo = quantile(cumulative_attributable, 0.025),
    cumulative_attributable_med = median(cumulative_attributable),
    cumulative_attributable_hi = quantile(cumulative_attributable, 0.975),
    cumulative_avoidable_lo = quantile(cumulative_avoidable, 0.025),
    cumulative_avoidable_med = median(cumulative_avoidable),
    cumulative_avoidable_hi = quantile(cumulative_avoidable, 0.975),
    .groups = "drop"
  )
annual_summary <- bind_rows(annual_rows)

# Exact age contributions to the primary pooled analysis use the all-40+ threshold,
# not separately solved subgroup thresholds.
age_delay_rows <- list()
age_cum_rows <- list()
primary_key <- paste("Metabolic risks", "Both", sep = "||")
primary_components <- components_by_key[[primary_key]]
g_primary <- get_reference_threshold("Metabolic risks", "Both", "All 40+ years")
overall_natural <- aggregate_natural(primary_components)
for (group in AGE_GROUPS[-1]) {
  comps <- select_components(primary_components, group)
  nat <- aggregate_natural(comps)
  for (start_year in START_YEARS) {
    attr_s <- controlled_attr(comps, start_year, g_primary)
    age_delay_rows[[length(age_delay_rows) + 1L]] <- data.frame(
      age_group = group, start_year = start_year, draw = seq_len(NS),
      cumulative_avoidable = colSums(nat$attr - attr_s)
    )
  }
  for (scenario in c("threshold_2025", "halt", "red10", "red20")) {
    attr_s <- if (scenario == "threshold_2025") controlled_attr(comps, 2025L, g_primary) else legacy_attr(comps, scenario)
    age_cum_rows[[length(age_cum_rows) + 1L]] <- data.frame(
      age_group = group, scenario = scenario, draw = seq_len(NS),
      cumulative_avoidable = colSums(nat$attr - attr_s)
    )
  }
}
age_delay_draws <- bind_rows(age_delay_rows) %>%
  group_by(start_year, draw) %>%
  mutate(total_cumulative_avoidable = sum(cumulative_avoidable),
         contribution_fraction = cumulative_avoidable / total_cumulative_avoidable) %>%
  ungroup()
age_delay_summary <- age_delay_draws %>%
  group_by(age_group, start_year) %>%
  summarise(
    cumulative_avoidable_lo = quantile(cumulative_avoidable, 0.025),
    cumulative_avoidable_med = median(cumulative_avoidable),
    cumulative_avoidable_hi = quantile(cumulative_avoidable, 0.975),
    contribution_fraction_med = 100 * median(contribution_fraction),
    .groups = "drop"
  )

age_cum_draws <- bind_rows(age_cum_rows) %>%
  group_by(scenario, draw) %>%
  mutate(total_cumulative_avoidable = sum(cumulative_avoidable),
         contribution_fraction = cumulative_avoidable / total_cumulative_avoidable) %>%
  ungroup()
age_cum_summary <- age_cum_draws %>%
  group_by(age_group, scenario) %>%
  summarise(
    cumulative_avoidable_lo = quantile(cumulative_avoidable, 0.025),
    cumulative_avoidable_med = median(cumulative_avoidable),
    cumulative_avoidable_hi = quantile(cumulative_avoidable, 0.975),
    contribution_fraction_med = 100 * median(contribution_fraction),
    .groups = "drop"
  )

# Reconciliation and validity checks.
ref_check <- delay_draws %>%
  filter(comparison == "same_intensity", start_year == 2025) %>%
  select(rei, sex, age_group, draw, rerun = annual_paf_reduction) %>%
  left_join(m52_ref %>% select(rei, sex, age_group, draw, reference = annual_paf_reduction),
            by = c("rei", "sex", "age_group", "draw"))

age_delay_total <- age_delay_draws %>% group_by(start_year, draw) %>%
  summarise(age_sum = sum(cumulative_avoidable), .groups = "drop")
all_delay_total <- delay_draws %>%
  filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years",
         comparison == "same_intensity") %>%
  select(start_year, draw, overall = cumulative_avoidable)
age_reconcile <- left_join(age_delay_total, all_delay_total, by = c("start_year", "draw"))

natural_zero <- cumulative_draws %>% filter(scenario == "natural")
legacy_order <- cumulative_draws %>%
  filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years",
         scenario %in% c("halt", "red10", "red20")) %>%
  select(scenario, draw, cumulative_avoidable) %>%
  pivot_wider(names_from = scenario, values_from = cumulative_avoidable)

same_intensity_monotonic <- delay_draws %>%
  filter(comparison == "same_intensity") %>%
  group_by(rei, sex, age_group, draw) %>%
  summarise(ok = all(diff(cumulative_avoidable[order(start_year)]) <= 1e-7), .groups = "drop")

same_target_resid <- delay_draws %>% filter(comparison == "same_2050_target")
validation <- data.frame(
  check = c(
    "Module 5.2 threshold draw reproduction maximum absolute difference",
    "Same-intensity delay trajectories monotonic proportion",
    "Minimum same-intensity delay cost",
    "Minimum equal-target delay cost",
    "Maximum positive equal-target 2050 residual",
    "Maximum absolute equal-target 2050 residual when reduction is positive",
    "Natural cumulative avoidable burden maximum absolute value",
    "Minimum cumulative avoidable burden under control scenarios",
    "Legacy ordering red20 >= red10 >= halt proportion",
    "Age contributions maximum absolute reconciliation error",
    "Threshold range minimum",
    "Threshold range maximum"
  ),
  value = c(
    max(abs(ref_check$rerun - ref_check$reference), na.rm = TRUE),
    mean(same_intensity_monotonic$ok),
    min(delay_draws$delay_cost[delay_draws$comparison == "same_intensity"], na.rm = TRUE),
    min(delay_draws$delay_cost[delay_draws$comparison == "same_2050_target"], na.rm = TRUE),
    max(pmax(same_target_resid$controlled_attr_2050 - same_target_resid$target_attr_2023, 0), na.rm = TRUE),
    max(abs((same_target_resid$controlled_attr_2050 - same_target_resid$target_attr_2023)[same_target_resid$annual_paf_reduction > 0]), na.rm = TRUE),
    max(abs(natural_zero$cumulative_avoidable), na.rm = TRUE),
    min(cumulative_draws$cumulative_avoidable[cumulative_draws$scenario != "natural"], na.rm = TRUE),
    mean(legacy_order$red20 >= legacy_order$red10 & legacy_order$red10 >= legacy_order$halt),
    max(abs(age_reconcile$age_sum - age_reconcile$overall), na.rm = TRUE),
    min(delay_draws$annual_paf_reduction, na.rm = TRUE),
    max(delay_draws$annual_paf_reduction, na.rm = TRUE)
  ),
  criterion = c("< 1e-12", "= 1", ">= -1e-6 DALYs", ">= -1e-6 DALYs",
    "< 0.1% of target", "< 0.1% of target", "< 1e-8 DALYs", ">= -1e-6 DALYs", "= 1", "< 1e-6 DALYs", ">= 0", "<= 1")
)

write.csv(delay_draws, file.path(work_dir, "m5_3_delay_draws.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(delay_summary, file.path(work_dir, "m5_3_delay_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(age_delay_summary, file.path(work_dir, "m5_3_delay_age_contributions.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(cumulative_draws, file.path(work_dir, "m5_4_cumulative_draws.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(cumulative_summary, file.path(work_dir, "m5_4_cumulative_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(annual_summary, file.path(work_dir, "m5_4_annual_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(age_cum_summary, file.path(work_dir, "m5_4_age_contributions.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(validation, file.path(work_dir, "validation_5_3_5_4.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# Publication-review figures: two-panel quantitative grids.
COLORS <- c("2025" = "#0072B2", "2030" = "#56B4E9", "2035" = "#E69F00", "2040" = "#D55E00")
delay_plot <- delay_summary %>%
  filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years",
         comparison == "same_intensity") %>%
  mutate(start_year_f = factor(start_year),
         cumulative_avoidable_med_m = cumulative_avoidable_med / 1e6,
         cumulative_avoidable_lo_m = cumulative_avoidable_lo / 1e6,
         cumulative_avoidable_hi_m = cumulative_avoidable_hi / 1e6,
         delay_label = ifelse(start_year == 2025, "Reference",
                              sprintf("Loss %.1f M", delay_cost_med / 1e6)))

p53a <- ggplot(delay_plot, aes(start_year_f, cumulative_avoidable_med_m, color = start_year_f)) +
  geom_errorbar(aes(ymin = cumulative_avoidable_lo_m, ymax = cumulative_avoidable_hi_m), width = 0.12, linewidth = 0.7) +
  geom_point(size = 3) +
  geom_text(aes(label = delay_label), nudge_y = -2.5, size = 3, show.legend = FALSE) +
  scale_color_manual(values = COLORS) +
  labs(title = "A  Cumulative benefit under the same control intensity",
       x = "Control start year", y = "Cumulative avoidable DALYs (million)") +
  theme_minimal(base_family = "Arial", base_size = 10.5) +
  theme(legend.position = "none", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11), axis.title = element_text(face = "bold"))

catchup_plot <- delay_summary %>%
  filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years",
         comparison == "same_2050_target") %>%
  mutate(start_year_f = factor(start_year))
p53b <- ggplot(catchup_plot, aes(start_year_f, annual_reduction_med, color = start_year_f)) +
  geom_errorbar(aes(ymin = annual_reduction_lo, ymax = annual_reduction_hi), width = 0.12, linewidth = 0.7) +
  geom_point(size = 3) +
  scale_color_manual(values = COLORS) +
  labs(title = "B  Catch-up intensity required for the same 2050 target",
       x = "Control start year", y = "Minimum annual PAF reduction (%)") +
  theme_minimal(base_family = "Arial", base_size = 10.5) +
  theme(legend.position = "none", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11), axis.title = element_text(face = "bold"))

scenario_levels <- c("natural", "halt", "red10", "red20", "threshold_2025")
scenario_labels <- c("Natural trend", "Hold 2023 PAF", "10% lower by 2050", "20% lower by 2050", "2025 offset threshold")
cum_plot <- cumulative_summary %>%
  filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years") %>%
  mutate(scenario = factor(scenario, levels = scenario_levels, labels = scenario_labels),
         total_med_m = cumulative_total_med / 1e6,
         total_lo_m = cumulative_total_lo / 1e6,
         total_hi_m = cumulative_total_hi / 1e6)
p54a <- ggplot(cum_plot, aes(total_med_m, scenario)) +
  geom_errorbar(aes(xmin = total_lo_m, xmax = total_hi_m), orientation = "y", width = 0.14, linewidth = 0.65, color = "#4B5563") +
  geom_point(size = 2.8, color = "#0072B2") +
  labs(title = "A  Cumulative ADOD burden, 2024–2050",
       x = "Cumulative DALYs among persons aged ≥40 years (million)", y = NULL) +
  theme_minimal(base_family = "Arial", base_size = 10.5) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11), axis.title.x = element_text(face = "bold"))

age_plot <- age_cum_summary %>%
  filter(scenario %in% c("halt", "red10", "red20", "threshold_2025")) %>%
  mutate(scenario = factor(scenario, levels = c("halt", "red10", "red20", "threshold_2025"),
                           labels = scenario_labels[c(2, 3, 4, 5)]),
         age_group = factor(age_group, levels = c("40-64 years", "65-79 years", "80+ years")))
p54b <- ggplot(age_plot, aes(scenario, cumulative_avoidable_med / 1e6, fill = age_group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c("40-64 years" = "#A6CEE3", "65-79 years" = "#1F78B4", "80+ years" = "#6A3D9A")) +
  labs(title = "B  Age distribution of cumulative avoidable DALYs",
       x = NULL, y = "Cumulative avoidable DALYs (million)", fill = "Age group") +
  theme_minimal(base_family = "Arial", base_size = 10.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(face = "bold", size = 11), axis.title.y = element_text(face = "bold"),
        legend.position = "top")

save_two_panel <- function(p1, p2, stem, width = 11.2, height = 5.1) {
  draw <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1, 1), "null"))))
    print(p1, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(p2, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  }
  png(file.path(figure_dir, paste0(stem, ".png")), width = width, height = height,
      units = "in", res = 320, bg = "white", type = "cairo")
  draw(); dev.off()
  cairo_pdf(file.path(figure_dir, paste0(stem, ".pdf")), width = width, height = height)
  draw(); dev.off()
}

save_two_panel(p53a, p53b, "Figure_5_3_Delay_Cost")
save_two_panel(p54a, p54b, "Figure_5_4_Cumulative_Burden")

cat("\nModule 5.3 primary results (pooled metabolic risks, both sexes, 40+):\n")
print(delay_summary %>%
        filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years") %>%
        select(comparison, start_year, annual_reduction_med, cumulative_avoidable_med,
               delay_cost_med, loss_fraction_med, target_residual_med))
cat("\nModule 5.4 cumulative results (pooled metabolic risks, both sexes, 40+):\n")
print(cumulative_summary %>%
        filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years") %>%
        select(scenario, cumulative_total_med, cumulative_attributable_med, cumulative_avoidable_med))
cat("\nValidation:\n")
print(validation)
cat("\nOutputs written to:\n", work_dir, "\n", figure_dir, "\n")
