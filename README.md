# Analysis code for neurological-disorder burden in China

This repository is the public-facing code snapshot for the manuscript:

> **Burden of neurological disorders in China, 1990–2023, with projections of Alzheimer's disease and other dementias and Parkinson's disease to 2050: a secondary analysis of the Global Burden of Disease Study 2023**
>
> Wang S, Gao D, Li J, et al. (2026). Manuscript prepared for submission; the target journal has not yet been fixed.

The repository contains R scripts for the principal decomposition, trend, projection, scenario, sensitivity, and validation analyses. Source GBD and UN population files are not redistributed; see `DATA_ACCESS.md`. The two definitions most liable to misinterpretation—the units in the historical decomposition and the reference point for the 10%/20% PAF scenarios—are stated explicitly in `ANALYSIS_DEFINITIONS.md`.

## Quick start

Requirements:

- R 4.6.0 or a compatible recent release;
- CRAN packages `dplyr`, `tidyr`, `ggplot2`, `ggtext`, and `data.table`;
- `INLA` and `BAPC` only for the Bayesian point-estimate cross-check;
- Python with pandas, numpy and openpyxl for input reconstruction and baseline diagnostics.

For the authoritative current main projection/scenario chain, rebuild inputs with `scripts/build_inputs.py` as described in `DATA_ACCESS.md`, then run scripts 04 and 05 from the repository root. Script 05 includes modules 5.1–5.4: prospective decomposition, draw-specific thresholds, later-start/equal-target comparisons and paired cumulative differences. All controlled PAF paths use the same-age/year/draw natural envelope. Numerical models and random seeds were retained from the manuscript pipeline.

Scripts 08 and 09 now use explicitly constructed current inputs; their validation and 2035 both-sex cross-check were rerun after updating the world-standard weights. See DATA_ACCESS.md for the input builder and horizon/prior configuration. Other ancillary scripts are not replacements for the current threshold/Figure 8 pipeline and were not all rerun in this scoped verification:

```sh
Rscript R/01_decomposition_3factor.R
Rscript R/02_decomposition_4factor_exact_shapley.R
Rscript R/03_eapc.R
Rscript R/04_proportional_change_projection.R
Rscript R/05_scenario_metabolic_counterfactual.R
Rscript R/06_sensitivity_fitwindow.R
Rscript R/07_sensitivity_paf_cap.R
Rscript R/08_validation_rmse.R
Rscript R/09_bapc_cross_validation.R
```

## Definitions that must remain aligned with the manuscript

### Historical decomposition

The count identity is

`B_t = P_t × sum_a(s_a,t × q_a,t)`,

where `q_a,t` is a per-person age-specific rate. If a source rate is reported per 100,000, it is divided by 100,000 before multiplication by population. The implementation in `R/01_decomposition_3factor.R` obtains `q_a,t` directly as age-specific count divided by age-specific population.

### 10% and 20% PAF scenarios

`R/05_scenario_metabolic_counterfactual.R` linearly moves each age-specific PAF from its 2023 value to 90% or 80% of that 2023 value in 2050. These scenarios are **not** defined as 10% or 20% reductions from the 2050 natural-trend PAF.

See `ANALYSIS_DEFINITIONS.md` for the complete equations.

## Script inventory

| Script | Main purpose | Current manuscript linkage |
|---|---|---|
| `R/01_decomposition_3factor.R` | Symmetric three-driver Das Gupta decomposition of changes in absolute burden | Historical decomposition; Figure 3 |
| `R/02_decomposition_4factor_exact_shapley.R` | Exact four-factor Shapley decomposition averaged over all 24 factor orderings | Risk-attributable decomposition; Figure 5 |
| `archive/02_decomposition_4factor_legacy.R.txt` | Earlier four-factor source retained as non-executable provenance | Archived only; not the authoritative Figure 5 implementation |
| `R/03_eapc.R` | EAPC estimation for annual ASR and PAF series | Segmented/historical risk trends |
| `R/04_proportional_change_projection.R` | Explicit Method 3 input and 1990–2023 anchored total-rate projection | Figure 6 and main projection results |
| `R/05_scenario_metabolic_counterfactual.R` | Complete modules 5.1–5.4 and independent assertions | Figures 7–8 and Table S3: threshold, later-start, equal-target, cumulative contrasts |
| `R/core/*.R` | Authoritative numerical core and validator | Called by 04/05; no private fallback |
| `scripts/build_inputs.py` | Explicit raw-data reconstruction, schemas and source hashes | Method 3 input |
| `scripts/check_inputs.py` | Verify builder provenance and every emitted input hash | Run before 04/05 |
| `scripts/reconcile_baselines.py` | Same-input baseline comparison and diagnostic contrasts | Supplementary Methods |
| `R/06_sensitivity_fitwindow.R` | Alternative projection fit windows and flat-rate comparison | Structural sensitivity analysis |
| `R/07_sensitivity_paf_cap.R` | Natural-trend PAF-cap sensitivity | PAF-model sensitivity |
| `R/08_validation_rmse.R` | 2014–2023 out-of-sample RMSE and bias evaluation | Internal projection evaluation |
| `R/09_bapc_cross_validation.R` | BAPC medium-term point-estimate cross-check | Alternative-model cross-check |

The integrated manuscript figures also use deterministic assembly scripts from the authors' analysis workspace. This repository should therefore be described as the public code snapshot for the principal numerical analyses, not as a byte-for-byte build system for every formatted figure or document.

## Reproducibility and interpretation

- Scripts 01 and 02 print closure diagnostics; closure errors should be near machine precision.
- Scripts that use Monte Carlo simulation set an explicit random seed. Small software- or RNG-version differences may affect interval endpoints beyond the reported precision.
- GBD uncertainty intervals, regression confidence intervals, and conditional model-based simulation intervals are distinct quantities and should not be relabelled interchangeably.
- PAF paths are modelled population-level counterfactuals, not named intervention effects or causal policy estimates.

## Data access

GBD 2023 data are available through the [GBD Results Tool](https://vizhub.healthdata.org/gbd-results/) and [GBD 2023 Sources Tool](https://ghdx.healthdata.org/gbd-2023/sources). World Population Prospects 2024 data are available from the [United Nations Population Division](https://population.un.org/wpp/). Follow `DATA_ACCESS.md` for expected files and directory layout.

## Citation and licence

Citation metadata are provided in `CITATION.cff`. The manuscript submission snapshot is published as [submission-2026-10-20](https://github.com/gjkn977/GBD-China-Neuro-Disorders/releases/tag/submission-2026-10-20), at code commit `72803b8a1c49046ac54b9a16ce8a446201198f05`. The release asset `Supplementary_Code.zip` is the same snapshot supplied with the manuscript, including a file-level SHA-256 manifest. The tag preserves the source as prepared before publication; this default-branch README records the published release without changing that source or the release asset. The earlier `v1.0` tag is retained as historical provenance. No Zenodo DOI has been assigned. Code is distributed under the MIT License.

## Contact

**Zhongwei Lv, MD**

Department of Nuclear Medicine, Shanghai Tenth People's Hospital, School of Medicine, Tongji University

Email: lvzwjs2020@163.com

## Independent natural baselines

The main model projects total rates from 1990–2023 slopes anchored to observed 2023 rates. The PAF model reconstructs ADOD DALYs for ages 40+ from separately fitted 2000–2023 risk-deleted rates and logit PAFs, without anchoring its fitted level to the observed 2023 value. Both use the same Method 3 population. Their 2050 simulation medians are 36.764 and 34.452 million DALYs. This is a model-definition contrast, not an intervention effect. Scenario differences use the PAF model's own natural branch only.

On Windows, an inherited Linux locale such as C.UTF-8 can prevent R from reading UTF-8 source files. Use an available Windows UTF-8 locale (tested: English_United States.utf8) for LANG/LC_ALL before running. Do not substitute old inputs to work around an encoding error.
