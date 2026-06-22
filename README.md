# Analysis code — GBD 2023 Neurological Disorders in China (1990–2023, projections to 2050)

This repository hosts the complete **R implementation** of the statistical analyses for the manuscript:

> **Burden of neurological disorders in China, 1990–2023, with projections to 2050: a systematic analysis for the Global Burden of Disease Study 2023.**
> *Wang S, Gao D, Li J, et al.* Submitted to *Alzheimer's Research & Therapy* (2026).

The scripts here reproduce every quantitative result reported in the main text, tables, and supplementary methods, starting from publicly available GBD 2023 inputs.

The figure-generation code (Python + matplotlib) is **not included** in this release: figures are deterministic visualisations of the CSV outputs produced by the scripts below, and the underlying numerical analyses are language-portable.

---

## 1. Quick start

**Requirements**
- R 4.6.0 or newer
- CRAN packages: `dplyr`, `tidyr`, `ggplot2`, `ggtext`, `data.table`
- For the BAPC cross-validation only: `INLA` (from <https://www.r-inla.org>) and `BAPC` (from R-Forge)

**Install (one-time)**
```r
install.packages(c("dplyr", "tidyr", "ggplot2", "ggtext", "data.table"))
# Optional, only for 09_bapc_cross_validation.R:
install.packages("INLA",
  repos = c(getOption("repos"),
            INLA = "https://inla.r-inla-download.org/R/stable"),
  dep = TRUE)
install.packages("BAPC", repos = "http://R-Forge.R-project.org")
```

**Run** (every script is launched from the project root and is fully self-contained):
```sh
Rscript R/01_decomposition_3factor.R
Rscript R/02_decomposition_4factor.R
Rscript R/03_eapc.R
Rscript R/04_proportional_change_projection.R
Rscript R/05_scenario_metabolic_counterfactual.R
Rscript R/06_sensitivity_fitwindow.R
Rscript R/07_sensitivity_paf_cap.R
Rscript R/08_validation_rmse.R
Rscript R/09_bapc_cross_validation.R
```
Scripts 01–08 complete in a few seconds each on a modern laptop; 09 takes 3–10 minutes per cause–sex (INLA).

---

## 2. Data inputs

The scripts read from a small number of derived input tables that join the public IHME GBD 2023 burden, population, and risk-factor downloads. **These inputs are not redistributed in this repository** in order to comply with the IHME free-data user agreement.

Please follow **`DATA_ACCESS.md`** for step-by-step instructions on:
- Which GBD/UN files to download from <https://vizhub.healthdata.org/gbd-results/>, <https://ghdx.healthdata.org/gbd-2023>, and <https://population.un.org/wpp/>
- The expected project-directory layout
- How to obtain the two short derived intermediate tables (`model_inputs_bapc.csv`, `model_inputs_scenario_ADOD_metabolic.csv`) from the corresponding author on request

---

## 3. File inventory and mapping to the manuscript

| # | Script | Analysis | Output | Manuscript section |
|---|--------|----------|--------|--------------------|
| 01 | `R/01_decomposition_3factor.R` | Three-factor Das Gupta decomposition (population growth, ageing, age-specific rate change) for seven causes × four measures, 1990 → 2023 | `decomposition_results.csv/.txt` | **Figure 3, Table S2; Results §3.1; Supp Methods §3.1** |
| 02 | `R/02_decomposition_4factor.R` | Four-component Das Gupta decomposition (growth, ageing, risk-deleted rate, risk-factor exposure) for the nine-risk GBD hierarchy; produces normalised 100% stacked output and Figure 5 | `Figure5_Metabolic4way_v2.{pdf,png}` | **Figure 5; Results §3.2; Supp Methods §3.2** |
| 03 | `R/03_eapc.R` | Estimated annual percentage change (EAPC) from log-linear regression of annual ASR / PAF (1990–2023, n = 34), with 95% CI from the t-distribution | `eapc_results.csv/.txt` | **Results §3.3 (Air pollution PAF EAPC −0.32; FPG PAF EAPC +0.52; etc.); Supp Methods §3.3** |
| 04 | `R/04_proportional_change_projection.R` | Per-age log-linear extrapolation of cause-specific rates 2024–2050, anchored at 2023 observed rates, with Monte Carlo (1000 draws) 95% uncertainty intervals | `projection_results_R.csv` | **Figure 6, Table S2; Results §4; Supp Methods §4** |
| 05 | `R/05_scenario_metabolic_counterfactual.R` | Four metabolic counterfactual scenarios (natural / halt / 10% reduction / 20% reduction) on ADOD attributable DALYs; logit-extrapolated PAF capped at 2× the 2023 value | `scenario_results_ADOD_metabolic_R.csv` | **Figure 7, Table S3; Results §5; Supp Methods §5** |
| 06 | `R/06_sensitivity_fitwindow.R` | Sensitivity of 2050 projections to alternative fit windows (1990–2023 main, 2009–2023, 2014–2023) and an ageing-only counterfactual | `sensitivity_fitwindow_results.csv` | **Figure S8; Supp Methods §7.1, §7.2** |
| 07 | `R/07_sensitivity_paf_cap.R` | Sensitivity of 2050 attributable DALYs to the natural-scenario PAF cap (1.5×, 2× main, 3×, no cap) | `sensitivity_paf_cap_results.csv` | **Figure S9; Supp Methods §7.3** |
| 08 | `R/08_validation_rmse.R` | Out-of-sample internal validation: fit on 1990–2013, predict 2014–2023, summarise per-series RMSE and median bias | `validation_results.csv` | **Figure S10; Supp Methods §7.4** |
| 09 | `R/09_bapc_cross_validation.R` | Bayesian age–period–cohort cross-check via INLA classic mode; used as a medium-term (2035) point-estimate check on the proportional-change projection (configurable via `BAPC_NPREDICT` environment variable) | `bapc_prevalence_<year>_<tag>.csv` | **Figure S7; Supp Methods §6** |

All deterministic numerical results are bit-for-bit reproducible. Monte Carlo quantiles (95% UI bounds in 04 and 05) differ at the third or fourth decimal place between independent runs because R uses a different random-number generator from NumPy. Increasing `NS` in 04/05 from 1000 to 10000 tightens this Monte Carlo noise to <0.3% but does not affect any reported finding.

---

## 4. Reproducibility

**Tested environment** (see `sessionInfo.txt`)
- R 4.6.0 (Windows 11; equivalent on macOS / Linux)
- `dplyr` 1.2.1, `tidyr` 1.3.2, `ggplot2` 4.0.3, `ggtext` 0.1.2, `data.table` 1.18.4
- `INLA` 26.5.21, `BAPC` 0.0.36 (for script 09)

**Random seeds.** Scripts 04 and 05 call `set.seed(42)` once before the main loop, so the Monte Carlo draws are reproducible *within* the R implementation.

**Closure / sanity checks.** Scripts 01 and 02 print the maximum closure error of the Das Gupta identity; both should be < 1 × 10⁻⁶ (machine precision). Scripts 03 and 04 print the regression summaries and median 2050 values for spot-checking against the manuscript.

---

## 5. Citation

If you use this code, please cite the manuscript:

> Wang S, Gao D, Li J, Feng W, Zhang M, Wu B, Lu G, Cai H, Lv Z.
> Burden of neurological disorders in China, 1990–2023, with projections to 2050:
> a systematic analysis for the Global Burden of Disease Study 2023.
> *Alzheimer's Research & Therapy*. 2026 (in submission). DOI: [to be added at acceptance].

A permanent code archive with a Zenodo DOI will be issued at acceptance and added here.

Machine-readable citation metadata is provided in `CITATION.cff`; GitHub renders a "Cite this repository" button in the sidebar that exports BibTeX or APA.

---

## 6. License

This code is released under the MIT License (see `LICENSE`).

---

## 7. Contact

Questions about the analyses should be directed to the corresponding author of the manuscript:

**Zhongwei Lv, MD**
Department of Nuclear Medicine, Shanghai Tenth People's Hospital
School of Medicine, Tongji University
Email: lvzwjs2020@163.com

For technical issues running this code, please open an [issue](../../issues) on this GitHub repository.
