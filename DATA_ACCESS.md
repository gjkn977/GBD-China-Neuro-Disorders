# Data access guide for reviewers

The analyses in this code release use **publicly available aggregated data** from the Global Burden of Disease (GBD) 2023 Study and the United Nations *World Population Prospects 2024 Revision*. **No raw or individual-level data are redistributed in this archive**; redistribution of IHME-licensed GBD outputs would violate the IHME free-data user agreement. Reviewers and readers must download the inputs themselves using the URLs below.

---

## 1. Required downloads

| File | Source | URL | Selection / query |
|------|--------|-----|-------------------|
| GBD 2023 neurological-disorder burden | IHME GBD Results Tool | <https://vizhub.healthdata.org/gbd-results/> | Location = China; Years = 1990–2023; Age = 20 five-year groups (`<5 years` … `95+ years`); Sex = Both, Male, Female; Cause = seven Level-3 neurological causes (ADOD, PD, Idiopathic epilepsy, Multiple sclerosis, Motor neuron disease, Headache disorders, plus Migraine and Tension-type headache); Measure = Prevalence, Incidence, Deaths, YLLs, YLDs, DALYs; Metric = Number |
| GBD 2023 risk-attributable burden (ADOD) | IHME GBD Results Tool | as above | Location = China; Years = 1990–2023; Age = 12 five-year groups (`40–44 years` … `95+ years`); Sex = Both; Cause = Alzheimer's disease and other dementias; Measure = DALYs; Metric = Number, Percent, Rate; Risk = nine factors (All risks; Environmental/occupational, Air pollution; Behavioural, Tobacco, High alcohol use; Metabolic, High fasting plasma glucose, High body-mass index) |
| GBD 2023 demographic file | IHME GHDx | <https://ghdx.healthdata.org/gbd-2023> | Population: China, 20 five-year groups, both sexes, 1990–2050 (historical + UN WPP-based projection) |
| GBD World Standard 2014 | Bundled in any GBD download | n/a | `age_stand.csv` with 21 groups (combine `<1` + `1–4` into a single `<5` group → 20 groups) |
| UN WPP 2024 Revision | UN DESA | <https://population.un.org/wpp/> | China, medium variant, 20 five-year groups by sex, 2024–2050 |

A free GHDx account is required to download IHME files. Each download generates a CSV named `IHME-GBD_2023_DATA-<hash>-<n>.csv`; the analysis scripts auto-detect these by glob pattern (`IHME-GBD_2023_DATA-*.csv`) and so do not require manual renaming.

---

## 2. Project layout expected by the scripts

Place the downloads under a single project root in the following structure (the scripts use `getwd()` plus recursive search, so any equivalent layout works):

```
<project_root>/
├── 补充数据/                                  ← raw IHME downloads
│   ├── 20agegroups_1990-2023(1)/
│   │   └── IHME-GBD_2023_DATA-05253f1e-1.csv     (burden, all causes × ages × measures)
│   ├── RF01/IHME-GBD_2023_DATA-9f27aa0d-1.csv    (risk-factor burden, part 1)
│   ├── RF02/IHME-GBD_2023_DATA-9f27aa0d-2.csv    (risk-factor burden, part 2)
│   ├── population_China(1).csv                   (historical + projected population)
│   └── age_stand.csv                             (GBD world standard 2014)
└── R/                                            ← scripts (this archive)
    ├── 01_decomposition_3factor.R
    ├── ...
    └── 09_bapc_cross_validation.R
```

Then run from the project root, for example:
```sh
Rscript R/01_decomposition_3factor.R
```

---

## 3. Derived intermediate tables (optional convenience)

Two reshaped CSVs are referenced by scripts 04–09:
- `model_inputs_bapc.csv` (~12 MB) — long-format join of the burden file × population file (cause × measure × sex × year × age × cases × pop)
- `model_inputs_scenario_ADOD_metabolic.csv` (~2 MB) — long-format extract of metabolic-risk PAFs for ADOD

These are **not bundled** with the code (IHME licensing). To regenerate them locally, a short reshape script is provided on request from the corresponding author (it is a 40-line pandas/dplyr join with no original analytical content). The scripts in this archive will look for the CSVs in the candidate paths listed at the top of each script (`claude-GBD数据挖掘/_archive_intermediate/csv_outputs/`, `Demo/`, `补充数据/`); placing them in any of those directories enables direct execution without going through the full reshape.

---

## 4. Reviewing without re-running

All analytical outputs that drive the manuscript's tables and figures (decomposition results, EAPCs, projections with 95% UIs, scenarios, sensitivity analyses, validation RMSE) are reported in:
- The main text and tables of the manuscript
- Tables S1–S5 of the Supplementary Materials
- Figures S1–S10 of the Supplementary Materials
- The Supplementary Methods (mathematical specification of every analysis)

Reviewers who wish to verify only the *interpretation* (not the numerical reproduction) can confirm the methodology from the Supplementary Methods without downloading any data.
