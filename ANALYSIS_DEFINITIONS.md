# Analysis definitions used in the current manuscript

This note records the two definitions that are most important for reproducing and interpreting the current manuscript. It should be read together with the R scripts and `DATA_ACCESS.md`.

## 1. Historical three-driver decomposition

For year `t`, total burden count is

`B_t = P_t × sum_a(s_a,t × q_a,t)`,

where:

- `B_t` is a burden count;
- `P_t` is total population;
- `s_a,t` is the share of the population in age group `a`; and
- `q_a,t` is the per-person age-specific burden rate.

When an input age-specific rate `r_a,t` is reported per 100,000 population, the rate used in the count identity is `q_a,t = r_a,t / 100,000`. Equivalently, the identity may be written as

`B_t = (P_t / 100,000) × sum_a(s_a,t × r_a,t)`.

The symmetric two-step Das Gupta components are:

`growth = (P_1 - P_0) / 2 × sum_a(s_a,0 q_a,0 + s_a,1 q_a,1)`

`ageing = (P_0 + P_1) / 4 × sum_a[(s_a,1 - s_a,0)(q_a,0 + q_a,1)]`

`epidemiological = (P_0 + P_1) / 4 × sum_a[(q_a,1 - q_a,0)(s_a,0 + s_a,1)]`

By construction, the three components sum to `B_1 - B_0`. Script `R/01_decomposition_3factor.R` computes `q` directly as age-specific count divided by age-specific population, so its numerical implementation is consistent with these units.

## 2. Reference PAF scenarios

Let `PAF_2023(a)` denote the observed 2023 PAF for age group `a`, and let

`u_t = (t - 2023) / (2050 - 2023)`.

The two linear reference scenarios are defined as:

`PAF_10%(a,t) = PAF_2023(a) × (1 - 0.10 u_t)`

`PAF_20%(a,t) = PAF_2023(a) × (1 - 0.20 u_t)`.

Consequently, the 2050 endpoints are 90% and 80% of the corresponding 2023 PAFs. They are not defined as 10% or 20% reductions from the PAF projected for 2050 under the natural-trend scenario. Script `R/05_scenario_metabolic_counterfactual.R` implements these definitions in the `red10` and `red20` branches.

These paths are illustrative population-level counterfactuals. They are not intervention dosages, programme coverage targets, or estimates of the effect of a named policy.

The implemented path is bounded above by the concurrent natural PAF in each age/year/draw: `min(reference_path, natural_PAF)`. Scenario ordering and non-negative natural-minus-scenario differences are implementation properties, not external validation.

## 3. Independent natural baselines

R/04 fits total rates over 1990–2023 and anchors projected levels to observed 2023 rates. R/05 fits unattributable rates and logit PAFs over 2000–2023 and reconstructs total burden using the fitted regression levels. Both use the same harmonised population, but they are not the same forecast branch. All PAF scenario contrasts use the R/05 natural branch only.

For pooled metabolic risks and both sexes, the 2050 simulation medians are 36.764 million DALYs in the primary branch and 34.452 million in the scenario-natural branch. Their −6.29% contrast is neither a scenario benefit nor a paired-draw effect. ADOD inputs below age 40 are zero, so age restriction does not explain this contrast. Run scripts/reconcile_baselines.py for same-input, order-dependent diagnostics of fitting window, observed-level anchor, and reconstruction. Deterministic centres and simulated medians are labelled separately.
