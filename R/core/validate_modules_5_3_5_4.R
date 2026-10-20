suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

root <- Sys.getenv("GBD_SECTION5_ROOT", unset = getwd())
data_dir <- Sys.getenv(
  "GBD_SECTION5_WORK_DIR_53_54",
  unset = file.path(root, "results/modules_5_3_5_4")
)
figure_dir <- Sys.getenv(
  "GBD_SECTION5_FIGURE_DIR",
  unset = file.path(root, "results/diagnostic_figures")
)

read_required <- function(name) {
  path <- file.path(data_dir, name)
  if (!file.exists(path)) stop("Missing required file: ", path)
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

d53 <- read_required("m5_3_delay_draws.csv")
s53 <- read_required("m5_3_delay_summary.csv")
a53 <- read_required("m5_3_delay_age_contributions.csv")
d54 <- read_required("m5_4_cumulative_draws.csv")
s54 <- read_required("m5_4_cumulative_summary.csv")
y54 <- read_required("m5_4_annual_summary.csv")
a54 <- read_required("m5_4_age_contributions.csv")
v54 <- read_required("validation_5_3_5_4.csv")

mono <- d53 %>% filter(comparison == "same_intensity") %>%
  group_by(rei, sex, age_group, draw) %>%
  summarise(ok = all(diff(cumulative_avoidable[order(start_year)]) <= 1e-7), .groups = "drop")
legacy <- d54 %>%
  filter(scenario %in% c("halt", "red10", "red20")) %>%
  select(rei, sex, age_group, draw, scenario, cumulative_avoidable) %>%
  pivot_wider(names_from = scenario, values_from = cumulative_avoidable)
key53 <- s53 %>% filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years",
                        comparison == "same_intensity") %>% arrange(start_year)
key54 <- s54 %>% filter(rei == "Metabolic risks", sex == "Both", age_group == "All 40+ years")

checks <- c(
  m53_draw_rows = nrow(d53) == 288000,
  m53_summary_rows = nrow(s53) == 288,
  m53_age_summary_rows = nrow(a53) == 12,
  m54_draw_rows = nrow(d54) == 180000,
  m54_summary_rows = nrow(s54) == 180,
  m54_annual_rows = nrow(y54) == 4860,
  m54_age_summary_rows = nrow(a54) == 12,
  m53_complete = !anyNA(d53[, c("annual_paf_reduction", "cumulative_avoidable", "delay_cost")]),
  m54_complete = !anyNA(d54[, c("cumulative_total", "cumulative_attributable", "cumulative_avoidable")]),
  delay_monotonic = all(mono$ok),
  delay_cost_nonnegative = min(d53$delay_cost) >= -1e-6,
  natural_avoidable_zero = max(abs(d54$cumulative_avoidable[d54$scenario == "natural"])) < 1e-8,
  controlled_avoidable_nonnegative = min(d54$cumulative_avoidable[d54$scenario != "natural"]) >= -1e-6,
  legacy_order = all(legacy$red20 >= legacy$red10 & legacy$red10 >= legacy$halt),
  key_delay_order = all(diff(key53$cumulative_avoidable_med) < 0),
  key_catchup_order = all(diff(s53$annual_reduction_med[
    s53$rei == "Metabolic risks" & s53$sex == "Both" & s53$age_group == "All 40+ years" &
      s53$comparison == "same_2050_target"][order(s53$start_year[
        s53$rei == "Metabolic risks" & s53$sex == "Both" & s53$age_group == "All 40+ years" &
          s53$comparison == "same_2050_target"])]) > 0),
  key_cumulative_total_positive = all(key54$cumulative_total_med > 0),
  embedded_validation = all(c(TRUE, TRUE, v54$value[1] < 1e-12, v54$value[2] == 1,
                              v54$value[3] >= -1e-6, v54$value[4] >= -1e-6,
                              v54$value[5] < 2240.7807, v54$value[6] < 2240.7807,
                              v54$value[7] < 1e-8, v54$value[8] >= -1e-6,
                              v54$value[9] == 1, v54$value[10] < 1e-6,
                              v54$value[11] >= 0, v54$value[12] <= 1))
)

required_figures <- c(
  "Figure_5_3_Delay_Cost.png", "Figure_5_3_Delay_Cost.pdf",
  "Figure_5_4_Cumulative_Burden.png", "Figure_5_4_Cumulative_Burden.pdf"
)
checks <- c(checks, figures_present = all(file.exists(file.path(figure_dir, required_figures))))

report <- data.frame(check = names(checks), passed = as.logical(checks))
write.csv(report, file.path(data_dir, "validation_assertions_5_3_5_4.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
print(report)
if (!all(checks)) stop("One or more Module 5.3-5.4 validation assertions failed")
cat("All Module 5.3-5.4 validation assertions passed.\n")
