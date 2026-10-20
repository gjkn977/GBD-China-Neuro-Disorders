# Data access and input reconstruction

Source GBD outputs and UN population downloads are not redistributed in this code snapshot. Obtain them from the [GBD Results Tool](https://vizhub.healthdata.org/gbd-results/) and [UN WPP downloads](https://population.un.org/wpp/downloads). Follow each provider's current terms. This guide describes the existing GBD 2023/WPP 2024 analysis, not newer releases.

## Required selections

China is GBD location_id 6. Use sexes Male (1), Female (2), Both (3); years 1990-2023. IDs below were checked against the actual archived downloads.

| Dataset | Selections |
|---|---|
| Neurological burden | Seven Level-3 causes: ADOD 543, PD 544, idiopathic epilepsy 545, multiple sclerosis 546, motor neuron disease 554, headache disorders 972, other neurological disorders 557. Migraine 547 and tension-type headache 548 are headache subcauses: retain for subgroup analyses but never add them again to the seven-cause total. Neurological disorders 542 is the parent, not an eighth cause. |
| Measures and metrics | Deaths 1, DALYs 2, YLDs 3, YLLs 4, prevalence 5, incidence 6. Request Number (metric 1) and Rate (3); risk files also need Percent (2). Retain val, lower, upper and dimension IDs/names. |
| Ages | Twenty groups: <5 (1), 5-9 (6) through 75-79 (20), 80-84 (30), 85-89 (31), 90-94 (32), 95+ (235). Also retain All ages (22) and Age-standardized (27) for reporting, but exclude them from age-group sums. |
| Risk attribution | ADOD DALYs, all three sexes, 1990-2023, the 12 groups 40-44 through 95+ plus All ages and Age-standardized; nine risks: All risk factors 169, Environmental/occupational risks 202, Air pollution 85, Behavioral risks 203, Tobacco 98, High alcohol use 102, Metabolic risks 104, high fasting plasma glucose 105, high BMI 108. Parent/component risks overlap and are not summed. |
| Historical population | GBD China population, 1990-2023, twenty ages, three sexes, Number. This is not a GBD projection through 2050. |
| World standard | Use the supplied data/standard/age_stand.csv, not the earlier GBD-2019-era weight file. Columns: age and std_population. Combine <1 and 1 to 4 at age_start 0, then normalise. The published rounded updated weights reproduce the four both-sex 2023 ADOD/PD prevalence/DALY ASRs within 0.001 per 100,000. |
| Future population | WPP2024_PopulationByAge5GroupSex_Medium.csv.gz from WPP 2024; China LocID=156, medium VarID=2, 2023-2050, PopMale/PopFemale in thousands. The 2023 denominator is required. Combine 95-99 and 100+ before calculating ratios. |

The original download dates cannot be recovered reliably from current file timestamps; they are not invented here. Retain original download filenames, query settings, download dates, and SHA-256 when downloading anew. The builder records source hashes and an ID lookup.

## Explicit reconstruction

Use Python with pandas, numpy and openpyxl. Run from this repository root; arbitrary absolute input paths are supported. No filename glob or private historical directory is searched.

```sh
python scripts/build_inputs.py --burden data/raw/burden.csv --population data/raw/population.csv --risk-csv data/raw/risk_part1.csv data/raw/risk_part2.csv --wpp data/raw/WPP2024_PopulationByAge5GroupSex_Medium.csv.gz --standard data/standard/age_stand.csv --out data/derived
python scripts/check_inputs.py --inputs data/derived
Rscript R/04_proportional_change_projection.R
Rscript R/05_scenario_metabolic_counterfactual.R
python scripts/reconcile_baselines.py --inputs data/derived --results results
```

Burden/risk CSVs retain GBD *_name, *_id, year, val, lower, upper columns. Population accepts the same GBD schema or the existing sex, age, year, pop extract in people. Only its 1990-2023 rows are used: previous future population is discarded.

For the existing source workbook, replace --risk-csv with --risk-workbook path/to/RF_workbook.xlsx (sheets Metabolic risks, High FPG, High BMI). This reconstructs the projection/scenario chain only; the nine-risk Figure 5 still requires the complete raw risk CSVs.

The builder generates:
- model_inputs_bapc_method3.csv: cause, measure, sex, year, age, cases, cases_upper, cases_lower, pop, age_start. Historical cases/pop remain source estimates; future cases are missing.
- model_inputs_scenario_ADOD_metabolic.csv: rei, cause, measure, metric, sex, age, year, val, upper, lower. Percent is a fraction (0-1), not a 0-100 number; original negative high-BMI values are retained. Model-domain clipping occurs in the R model, not the source extract.
- age_stand.csv; Figure 5 derived extracts Pop_China_1990-2023.csv and 1990-2023_ns.csv; Rf_01.csv/Rf_02.csv when two risk CSVs are supplied.
- input_manifest.json and source_id_lookup.csv.

Method 3 replaces future population only:
Male/Female P(a,t) = GBD P(a,2023) * WPP P(a,t) / WPP P(a,2023);
Both = Male + Female.
The builder rejects duplicate keys, incomplete historical/future grids, missing disease counts, nonpositive populations, incomplete PAFs, incorrect PAF units, and sex-additivity errors. It does not reconstruct original GBD posterior draws.

## Configuration and outputs

Set GBD_INPUT_DIR and GBD_OUTPUT_DIR to choose explicit derived-input/output directories for scripts 04/05. Defaults are data/derived and results. Missing inputs stop execution, rather than falling back to legacy files. Run 04 before 05.

The main projection is results/projection/projection_results_method3.csv. Prospective decomposition and thresholds are under results/modules_5_1_5_2; later-start/equal-target/paired cumulative contrasts are under results/modules_5_3_5_4. Validation assertions are generated by the release itself.

## Validation and the 2035 Bayesian age-period cross-check

Run `Rscript R/08_validation_rmse.R` after input construction. This uses the same derived long input and updated standard as script 04, training on 1990–2013 and testing 2014–2023. Results are written to `results/validation/validation_results.csv`.

Construct the BAPC matrices independently from the same derived inputs:

```sh
python scripts/build_bapc_inputs.py
BAPC_NPREDICT=12 BAPC_PERIOD_U=0.05 BAPC_SEXES=Both Rscript R/09_bapc_cross_validation.R
```

On PowerShell set `$env:BAPC_NPREDICT='12'`, `$env:BAPC_PERIOD_U='0.05'`, and `$env:BAPC_SEXES='Both'` before running Rscript. The default inputs are `data/derived/bapc`; `BAPC_INPUT_DIR` and `BAPC_OUTPUT_DIR` permit explicit alternate locations. Optional `BAPC_LIBRARY` points to an already installed library containing BAPC. INLA must also be installed. No private workspace directory is searched.

Script 09 uses only population rows through the selected horizon. The 2035 configuration fits both-sex ADOD/PD prevalence with age RW2, period drift PC prior `(0.05, 0.01)`, no cohort or overdispersion term, rounded historical counts, and a 12-year forecast. The output contains 92 rows (two causes × 46 years, 1990–2035). Figure S7 compares posterior mean ASRs from this output with the median ASRs from the current script-04 projection; BAPC credible intervals are not used as independent forecast uncertainty.

The standard-weight source is the published [GBD world population age-standard table](https://journal.paho.org/sites/default/files/2025-12/132-25-0708-martinez-supplementary-materials-final.pdf). Infant weights were combined without double-counting overlapping infant aggregate rows; the distributed file contains 21 non-overlapping groups. The old standard is not silently substituted. GBD-2023 summaries use the updated world standard as described in the [GBD 2023 capstone](https://doi.org/10.1016/S0140-6736(25)01637-X).

Scripts 01/03/06–07 remain ancillary implementations with their documented inputs; they are not the threshold or Figure 8 pipeline. Rebuilding every publication-formatted figure is outside this numerical release. Historical GBD UIs, EAPC CIs and conditional model-based simulation intervals are different quantities.
