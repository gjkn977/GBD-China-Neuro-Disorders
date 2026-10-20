"""Compare independent ADOD baselines without altering either primary model.

Deterministic diagnostic steps are order-dependent model contrasts, not causal
contributions. Simulation medians remain separate from zero-deviate centres.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

ADOD = "Alzheimer's disease and other dementias"
DALYS = 'DALYs (Disability-Adjusted Life Years)'


def fitted(x, y, year):
    keep = np.isfinite(y) & (y > 0)
    slope, intercept = np.polyfit(x[keep], np.log(y[keep]), 1)
    return np.exp(intercept + slope * year), slope


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', required=True, type=Path)
    p.add_argument('--results', required=True, type=Path)
    args = p.parse_args()
    d = pd.read_csv(args.inputs / 'model_inputs_bapc_method3.csv')
    d = d[d.cause.eq(ADOD) & d.measure.eq(DALYS) & d.sex.eq('Both')]
    risk = pd.read_csv(args.inputs / 'model_inputs_scenario_ADOD_metabolic.csv')
    risk = risk[risk.rei.eq('Metabolic risks') & risk.sex.eq('Both') &
                risk.measure.eq(DALYS) & risk.metric.eq('Percent')]
    primary = pd.read_csv(args.results / 'projection/projection_results_method3.csv')
    primary = primary[primary.cause.eq(ADOD) & primary.measure.eq(DALYS) & primary.sex.eq('Both')]
    scenario = pd.read_csv(args.results / 'modules_5_3_5_4/m5_4_annual_summary.csv')
    scenario = scenario[scenario.rei.eq('Metabolic risks') & scenario.sex.eq('Both') &
                        scenario.age_group.eq('All 40+ years') & scenario.scenario.eq('natural')]
    rows = []
    for year in [2023, 2035, 2050]:
        values = dict(main_all_age_centre=0., main_40plus_centre=0.,
                      short_window_anchored_centre=0., short_window_fitted_level_centre=0.,
                      reconstructed_paf_centre=0.)
        for age_start, hist in d[d.year.le(2023)].groupby('age_start'):
            hist = hist.sort_values('year')
            x = hist.year.to_numpy(float)
            rate = (hist.cases / hist['pop']).to_numpy(float)
            pop_year = float(d[d.age_start.eq(age_start) & d.year.eq(year)]['pop'].iloc[0])
            if not np.any(rate > 0):
                continue
            _, slope = fitted(x, rate, year)
            full = float(rate[-1] * np.exp(slope * (year - 2023)) * pop_year)
            values['main_all_age_centre'] += full
            if age_start < 40:
                continue
            values['main_40plus_centre'] += full
            mask = x >= 2000
            short, short_slope = fitted(x[mask], rate[mask], year)
            values['short_window_anchored_centre'] += float(rate[-1] * np.exp(short_slope * (year-2023)) * pop_year)
            values['short_window_fitted_level_centre'] += float(short * pop_year)
            h = hist.merge(risk[['age', 'year', 'val']], on=['age', 'year'], validate='one_to_one')
            pf = np.clip(h.val.to_numpy(float), 1e-6, .95)
            unrate = (h.cases / h['pop']).to_numpy(float) * (1-pf)
            un, _ = fitted(x[mask], unrate[mask], year)
            b, a = np.polyfit(x[mask], np.log(pf[mask]/(1-pf[mask])), 1)
            pnat = min(max(1/(1+np.exp(-(a+b*year))), 1e-6), 2*pf[-1], .95)
            values['reconstructed_paf_centre'] += float(un * pop_year / (1-pnat))
        # 2023 is observed; fitted-level entries expose lack of anchoring in the scenario model.
        main_med = float(primary[primary.year.eq(year)].count_med.iloc[0])
        scenario_med = (float(d[d.year.eq(2023) & d.age_start.ge(40)].cases.sum())
                        if year == 2023 else float(scenario[scenario.year.eq(year)].total_med.iloc[0]))
        rows.append({'year': year, 'main_simulation_median': main_med,
                     'scenario_natural_simulation_median': scenario_med,
                     'median_difference': scenario_med-main_med,
                     'median_difference_pct_of_main': 100*(scenario_med-main_med)/main_med,
                     **values})
    out = args.results / 'baseline_reconciliation.csv'
    frame = pd.DataFrame(rows)
    frame.to_csv(out, index=False)
    print(frame.to_string(index=False))


if __name__ == '__main__':
    main()
