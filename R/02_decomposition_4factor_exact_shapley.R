#!/usr/bin/env Rscript

# Exact four-factor Shapley decomposition used for the current manuscript.
# Run from the repository root after placing the derived inputs listed in
# DATA_ACCESS.md under data/derived, or override GBD_FIG5_INPUT_DIR.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

project_root <- chartr(
  "\\", "/",
  Sys.getenv("GBD_FIG5_PROJECT_ROOT", unset = getwd())
)
input_dir <- chartr(
  "\\", "/",
  Sys.getenv(
    "GBD_FIG5_INPUT_DIR",
    unset = file.path(project_root, "data", "derived")
  )
)
output_dir <- Sys.getenv(
  "GBD_FIG5_OUTPUT_DIR",
  unset = file.path(project_root, "results", "figure5_exact_shapley")
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

years <- c(1990L, 2023L)
age_order <- c(
  "<5 years", "5-9 years", "10-14 years", "15-19 years",
  "20-24 years", "25-29 years", "30-34 years", "35-39 years",
  "40-44 years", "45-49 years", "50-54 years", "55-59 years",
  "60-64 years", "65-69 years", "70-74 years", "75-79 years",
  "80-84 years", "85-89 years", "90-94 years", "95+ years"
)
young_ages <- age_order[seq_len(8)]
risks <- c(
  "All risk factors",
  "Environmental/occupational risks",
  "Air pollution",
  "Behavioral risks",
  "Tobacco",
  "High alcohol use",
  "Metabolic risks",
  "High fasting plasma glucose",
  "High body-mass index"
)
cause <- "Alzheimer's disease and other dementias"
measure <- "DALYs (Disability-Adjusted Life Years)"

read_selected <- function(path, columns) {
  data.table::fread(
    file = path,
    select = columns,
    encoding = "UTF-8",
    showProgress = FALSE
  )
}

pop <- read_selected(
  file.path(input_dir, "Pop_China_1990-2023.csv"),
  c("location_name", "sex_name", "age_name", "metric_name", "year", "val")
)
pop <- unique(pop[
  location_name == "China" & sex_name == "Both" & metric_name == "Number" &
    year %in% years & age_name %in% age_order,
  .(year = as.integer(year), age_name, population = as.numeric(val))
])
stopifnot(nrow(pop) == length(years) * length(age_order))

total <- read_selected(
  file.path(input_dir, "1990-2023_ns.csv"),
  c(
    "location_name", "sex_name", "age_name", "cause_name",
    "measure_name", "metric_name", "year", "val"
  )
)
total <- unique(total[
  location_name == "China" & sex_name == "Both" & cause_name == cause &
    measure_name == measure & metric_name == "Rate" & year %in% years &
    age_name %in% age_order,
  .(year = as.integer(year), age_name, total_rate_per_100k = as.numeric(val))
])
stopifnot(nrow(total) == length(years) * length(age_order))

rf_columns <- c(
  "location_name", "sex_name", "age_name", "cause_name", "rei_name",
  "measure_name", "metric_name", "year", "val"
)
rf <- rbindlist(
  lapply(
    c("Rf_01.csv", "Rf_02.csv"),
    function(name) read_selected(file.path(input_dir, name), rf_columns)
  ),
  use.names = TRUE
)
rf <- unique(rf[
  location_name == "China" & sex_name == "Both" & cause_name == cause &
    measure_name == measure & rei_name %in% risks & year %in% years
])

paf_raw <- unique(rf[
  metric_name == "Percent" & age_name %in% age_order,
  .(rei_name, year = as.integer(year), age_name, paf = as.numeric(val))
])
paf_grid <- CJ(rei_name = risks, year = years, age_name = age_order, unique = TRUE)
paf_grid <- merge(
  paf_grid,
  paf_raw,
  by = c("rei_name", "year", "age_name"),
  all.x = TRUE,
  sort = FALSE
)
paf_grid[is.na(paf) & age_name %in% young_ages, paf := 0]
if (paf_grid[is.na(paf), .N] > 0L) {
  stop("Missing age-specific PAF estimates outside the prespecified structural-zero ages")
}
if (paf_grid[paf >= 1, .N] > 0L) {
  stop("PAF values at or above one are incompatible with the attribution multiplier")
}

direct <- unique(rf[
  metric_name == "Number" & tolower(age_name) == "all ages",
  .(rei_name, year = as.integer(year), direct_attributable_dalys = as.numeric(val))
])
if (nrow(direct) != length(risks) * length(years)) {
  stop("Direct all-age attributable DALY endpoints are incomplete")
}

base <- merge(pop, total, by = c("year", "age_name"), all = FALSE)
base <- merge(base, paf_grid, by = c("year", "age_name"), allow.cartesian = TRUE)
base[, age_index := match(age_name, age_order)]
setorder(base, rei_name, year, age_index)

factor_state <- function(risk, year_value) {
  x <- base[rei_name == risk & year == year_value]
  stopifnot(nrow(x) == length(age_order), identical(x$age_name, age_order))
  P <- sum(x$population)
  c_age <- x$population / P
  rate_person <- x$total_rate_per_100k / 100000
  m <- rate_person * (1 - x$paf)
  e <- x$paf / (1 - x$paf)
  A <- P * sum(c_age * m * e)
  list(P = P, c = c_age, m = m, e = e, A = A)
}

permutations <- as.matrix(expand.grid(rep(list(seq_len(4)), 4)))
permutations <- permutations[
  apply(permutations, 1, function(x) length(unique(x)) == 4L),
  ,
  drop = FALSE
]
stopifnot(nrow(permutations) == 24L)

exact_shapley <- function(f) {
  effects <- numeric(4)
  for (i in seq_len(nrow(permutations))) {
    state <- rep(1L, 4)
    previous <- f(state)
    for (factor_id in permutations[i, ]) {
      state[factor_id] <- 2L
      current <- f(state)
      effects[factor_id] <- effects[factor_id] + current - previous
      previous <- current
    }
  }
  effects / nrow(permutations)
}

results <- lapply(risks, function(risk) {
  f0 <- factor_state(risk, years[1])
  f1 <- factor_state(risk, years[2])
  factors <- list(
    P = list(f0$P, f1$P),
    c = list(f0$c, f1$c),
    m = list(f0$m, f1$m),
    e = list(f0$e, f1$e)
  )
  evaluate <- function(state) {
    P <- factors$P[[state[1]]]
    c_age <- factors$c[[state[2]]]
    m <- factors$m[[state[3]]]
    e <- factors$e[[state[4]]]
    P * sum(c_age * m * e)
  }
  effects <- exact_shapley(evaluate)
  delta <- f1$A - f0$A
  direct0 <- direct[rei_name == risk & year == years[1], direct_attributable_dalys]
  direct1 <- direct[rei_name == risk & year == years[2], direct_attributable_dalys]
  data.frame(
    rei_name = risk,
    reconstructed_1990 = f0$A,
    reconstructed_2023 = f1$A,
    abs_change = delta,
    growth = effects[1],
    ageing = effects[2],
    risk_deleted = effects[3],
    exposure = effects[4],
    growth_pct = 100 * effects[1] / delta,
    ageing_pct = 100 * effects[2] / delta,
    risk_deleted_pct = 100 * effects[3] / delta,
    exposure_pct = 100 * effects[4] / delta,
    contribution_sum_pct = 100 * sum(effects) / delta,
    closure_error = sum(effects) - delta,
    direct_1990 = direct0,
    direct_2023 = direct1,
    direct_abs_change = direct1 - direct0,
    reconstruction_residual_1990 = f0$A - direct0,
    reconstruction_residual_2023 = f1$A - direct1,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

stopifnot(
  max(abs(results$closure_error)) < 1e-6,
  max(abs(results$contribution_sum_pct - 100)) < 1e-8,
  all(is.finite(as.matrix(results[, setdiff(names(results), "rei_name")]))),
  all(sign(results$reconstructed_1990) == sign(results$direct_1990)),
  all(sign(results$reconstructed_2023) == sign(results$direct_2023))
)

results <- results %>%
  mutate(
    reconstruction_residual_1990_pct = 100 * reconstruction_residual_1990 / direct_1990,
    reconstruction_residual_2023_pct = 100 * reconstruction_residual_2023 / direct_2023
  )

source_csv <- file.path(output_dir, "figure5_all_age_exact_shapley.csv")
write.csv(results, source_csv, row.names = FALSE, fileEncoding = "UTF-8")

palette <- c(
  growth = "#E69F00",
  ageing = "#009E73",
  risk_deleted = "#9A9A9A",
  exposure = "#CC79A7"
)

plot_data <- results %>%
  transmute(
    rei_name,
    norm_growth = growth_pct,
    norm_ageing = ageing_pct,
    norm_risk_deleted = risk_deleted_pct,
    norm_exposure = exposure_pct,
    abs_change_DALYs = abs_change,
    rel_growth_pct = 100 * abs_change / reconstructed_1990
  )

factor_labels <- c(
  growth = "Change due to population growth",
  ageing = "Change due to population ageing",
  risk_deleted = "Change due to risk-deleted DALY rate",
  exposure = "Change due to risk-factor exposure"
)

plot_long <- plot_data %>%
  pivot_longer(
    cols = starts_with("norm_"),
    names_to = "factor",
    values_to = "pct"
  ) %>%
  mutate(
    factor = factor(
      factor,
      levels = c("norm_growth", "norm_ageing", "norm_risk_deleted", "norm_exposure"),
      labels = unname(factor_labels)
    )
  )

rei_order_raw <- c(
  "High body-mass index", "High fasting plasma glucose", "Metabolic risks",
  "High alcohol use", "Tobacco", "Behavioral risks", "Air pollution",
  "Environmental/occupational risks", "All risk factors"
)
rei_order_labels <- c(
  "L2_BMI", "L2_FPG", "L1_Metabolic", "L2_Alcohol", "L2_Tobacco",
  "L1_Behavioral", "L2_AirPol", "L1_Environmental", "L0_All"
)
relabel <- setNames(rei_order_labels, rei_order_raw)
plot_long$rei_name <- factor(relabel[as.character(plot_long$rei_name)], levels = rei_order_labels)
plot_data$rei_name <- factor(relabel[as.character(plot_data$rei_name)], levels = rei_order_labels)

y_axis_labels <- c(
  L2_BMI = expression(plain("    High body-mass index")),
  L2_FPG = expression(plain("    High fasting plasma glucose")),
  L1_Metabolic = expression(bold("Metabolic risks")),
  L2_Alcohol = expression(plain("    High alcohol use")),
  L2_Tobacco = expression(plain("    Tobacco")),
  L1_Behavioral = expression(bold("Behavioral risks")),
  L2_AirPol = expression(plain("    Air pollution")),
  L1_Environmental = expression(bold("Environmental/occupational risks")),
  L0_All = expression(bold("All risk factors"))
)

figure <- ggplot(plot_long, aes(x = pct, y = rei_name, fill = factor)) +
  geom_col(
    position = position_stack(reverse = TRUE),
    width = 0.65,
    color = "white",
    linewidth = 0.4
  ) +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "#444444") +
  geom_vline(xintercept = 100, linewidth = 0.4, color = "#888888", linetype = "dashed") +
  geom_text(
    data = plot_data,
    aes(
      x = 158,
      y = rei_name,
      label = sprintf("%+.0fk DALYs  (%+.0f%%)", abs_change_DALYs / 1000, rel_growth_pct)
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.0,
    color = "#222222",
    family = "Arial"
  ) +
  geom_text(
    data = data.frame(
      x = 158,
      y = length(rei_order_labels) + 0.9,
      label = "Net change in attributable\nDALYs (1990\u20132023)"
    ),
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0.5,
    size = 2.7,
    fontface = "bold",
    color = "#444444",
    family = "Arial",
    lineheight = 0.9
  ) +
  scale_fill_manual(values = setNames(unname(palette), unname(factor_labels))) +
  scale_x_continuous(breaks = c(-50, 0, 50, 100, 150), expand = c(0, 0)) +
  scale_y_discrete(labels = y_axis_labels) +
  coord_cartesian(xlim = c(-50, 150), clip = "off") +
  labs(
    x = "Contribution to change in ADOD attributable DALYs, 1990\u20132023 (%)",
    y = NULL,
    fill = NULL
  ) +
  theme_minimal(base_size = 9.5, base_family = "Arial") +
  theme(
    legend.position = "bottom",
    legend.justification = "center",
    legend.box.just = "center",
    legend.text = element_text(size = 8.8),
    legend.box.spacing = grid::unit(0.1, "lines"),
    axis.text.y = element_text(size = 9.5, color = "#222222"),
    axis.text.x = element_text(size = 9.0),
    axis.title.x = element_text(size = 9.5, face = "bold", hjust = 0.5, margin = margin(t = 6)),
    panel.grid.major.x = element_line(color = "#ECECEC", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(t = 12, r = 165, b = 4, l = 4)
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

png_path <- file.path(output_dir, "Figure5_Risk_Hierarchy_Decomposition_exact_shapley.png")
pdf_path <- file.path(output_dir, "Figure5_Risk_Hierarchy_Decomposition_exact_shapley.pdf")
ggsave(
  png_path,
  figure,
  width = 9.5,
  height = 4.4,
  units = "in",
  dpi = 220,
  bg = "white",
  type = "cairo"
)
ggsave(
  pdf_path,
  figure,
  width = 9.5,
  height = 4.4,
  units = "in",
  device = cairo_pdf,
  family = "Arial"
)

cat("Figure 5 all-age exact-Shapley build completed\n")
print(
  results %>%
    select(
      rei_name,
      abs_change,
      growth_pct,
      ageing_pct,
      risk_deleted_pct,
      exposure_pct,
      closure_error,
      reconstruction_residual_1990_pct,
      reconstruction_residual_2023_pct
    )
)
cat("CSV:", source_csv, "\n")
cat("PNG:", png_path, "\n")
cat("PDF:", pdf_path, "\n")
