# ========================================================================
# 07. Sensitivity of 2050 attributable ADOD DALYs to the PAF cap
# ------------------------------------------------------------------------
# Re-runs the natural-trend metabolic scenario (see 05_*.R) under four
# alternative caps on the logit-extrapolated PAF in 2050:
#   1.5x PAF(2023), 2x PAF(2023) [main], 3x PAF(2023), and no cap.
# Reports 2050 attributable ADOD DALYs (millions) for metabolic-cluster,
# high fasting plasma glucose, and high body-mass index (both sexes, 40+).
#
# Inputs:
#   model_inputs_bapc.csv                    ADOD cases + pop 1990-2050
#   model_inputs_scenario_ADOD_metabolic.csv  metabolic PAF 1990-2023
# Outputs (printed; also writes 分析结果/sensitivity_paf_cap_results.csv):
#   2050 attributable DALYs by risk and cap
# ------------------------------------------------------------------------
# Run (from project root):
#   Rscript 分析脚本/R/07_sensitivity_paf_cap.R
# ========================================================================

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
if (is.na(input_bapc)) stop("model_inputs_bapc.csv not found")
if (is.na(input_scn))  stop("model_inputs_scenario_ADOD_metabolic.csv not found")

cat("[input] bapc     =", input_bapc, "\n")
cat("[input] scenario =", input_scn,  "\n\n")

bapc <- read.csv(input_bapc, check.names = FALSE, stringsAsFactors = FALSE)
scn  <- read.csv(input_scn,  check.names = FALSE, stringsAsFactors = FALSE)

ADOD  <- "Alzheimer's disease and other dementias"
DALYS <- "DALYs (Disability-Adjusted Life Years)"
RISKS <- c("Metabolic risks", "High fasting plasma glucose", "High body-mass index")
HIST  <- 1990:2023
FIT   <- 2000:2023

tot <- bapc[bapc$cause == ADOD & bapc$measure == DALYS,
            c("sex", "age", "year", "cases", "pop")]
names(tot)[names(tot) == "cases"] <- "tot_dalys"

loglin <- function(years, vals) {
  years <- as.numeric(years); vals <- as.numeric(vals); m <- vals > 0 & !is.na(vals)
  if (sum(m) < 2) {
    v <- if (any(m)) tail(vals[m], 1) else 0
    return(function(y) rep(v, length(y)))
  }
  fit <- lm(log(vals[m]) ~ years[m])
  b   <- unname(coef(fit))
  function(y) exp(b[1] + b[2] * as.numeric(y))
}

logit_extrap <- function(years, paf) {
  years <- as.numeric(years)
  p     <- pmin(pmax(as.numeric(paf), 1e-6), 1 - 1e-6)
  if (length(p) < 2) {
    v <- if (length(p)) tail(p, 1) else 1e-6
    return(function(y) rep(v, length(y)))
  }
  z   <- log(p / (1 - p))
  fit <- lm(z ~ years)
  b   <- unname(coef(fit))
  function(y) 1 / (1 + exp(-(b[1] + b[2] * as.numeric(y))))
}

natural_2050 <- function(rei, cap) {
  paf <- scn[scn$rei == rei & scn$measure == DALYS & scn$metric == "Percent",
             c("sex", "age", "year", "val")]
  names(paf)[names(paf) == "val"] <- "paf"
  ages <- setdiff(unique(paf$age), c("Age-standardized", "All ages", "All Ages"))
  total <- 0
  for (age in ages) {
    h <- merge(tot[tot$sex == "Both" & tot$age == age & tot$year %in% HIST, ],
               paf[paf$sex == "Both" & paf$age == age, ],
               by = c("sex", "age", "year"))
    h <- h[order(h$year), ]
    if (nrow(h) == 0) next
    h$attr <- h$tot_dalys * h$paf
    h$unattr_rate <- (h$tot_dalys - h$attr) / h$pop
    fp <- tot$pop[tot$sex == "Both" & tot$age == age & tot$year == 2050]
    if (length(fp) == 0) next
    mask <- h$year %in% FIT
    unattr_2050 <- loglin(h$year[mask], h$unattr_rate[mask])(2050) * fp[1]
    paf_2023    <- tail(h$paf, 1)
    pn          <- logit_extrap(h$year[mask], h$paf[mask])(2050)
    if (!is.null(cap)) pn <- min(pn, cap * paf_2023)
    pn <- min(max(pn, 1e-6), 0.95)
    total <- total + unattr_2050 * pn / (1 - pn)
  }
  total
}

cat(sprintf("%-30s %10s %12s %10s %10s\n",
            "risk", "1.5x", "2x (used)", "3x", "no cap"))
rows <- list()
for (rei in RISKS) {
  vals <- c(
    natural_2050(rei, 1.5),
    natural_2050(rei, 2.0),
    natural_2050(rei, 3.0),
    natural_2050(rei, NULL)
  ) / 1e6
  cat(sprintf("%-30s %9.2fM %9.2fM %9.2fM %9.2fM\n",
              rei, vals[1], vals[2], vals[3], vals[4]))
  rows[[length(rows) + 1L]] <- data.frame(
    risk = rei,
    attr_2050_M_cap_1p5x  = vals[1],
    attr_2050_M_cap_2x    = vals[2],
    attr_2050_M_cap_3x    = vals[3],
    attr_2050_M_no_cap    = vals[4],
    row.names = NULL)
}

out_dir <- file.path(proj_root, "分析结果")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(do.call(rbind, rows),
          file.path(out_dir, "sensitivity_paf_cap_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("\nWrote: ", file.path(out_dir, "sensitivity_paf_cap_results.csv"), "\n")
