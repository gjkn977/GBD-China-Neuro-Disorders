"""Build current Method 3 inputs from explicitly selected licensed downloads.

No recursive discovery, legacy-directory fallback, or source-data redistribution.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

AGES = ['<5 years'] + [f'{a}-{a+4} years' for a in range(5, 95, 5)] + ['95+ years']
CAUSES = ["Alzheimer's disease and other dementias", "Parkinson's disease"]
MEASURES = ['DALYs (Disability-Adjusted Life Years)', 'Prevalence']
RISKS = ['Metabolic risks', 'High fasting plasma glucose', 'High body-mass index']
SEXES = ['Both', 'Female', 'Male']
RENAME = {'cause_name': 'cause', 'measure_name': 'measure', 'sex_name': 'sex',
          'age_name': 'age', 'metric_name': 'metric', 'rei_name': 'rei'}


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def require_unique(d, keys, label):
    if d.duplicated(keys).any():
        raise ValueError(f'{label}: duplicate keys {keys}; select one location/population stratum')

def validate_standard(path):
    std=pd.read_csv(path)
    if not {'age','std_population'}.issubset(std.columns):
        raise ValueError('Standard population requires age and std_population columns')
    canonical=pd.read_csv(Path(__file__).resolve().parents[1]/'data/standard/age_stand.csv')
    supplied=std.set_index('age').std_population.sort_index()
    expected=canonical.set_index('age').std_population.sort_index()
    if not supplied.index.equals(expected.index) or not np.allclose(supplied,expected,rtol=0,atol=1e-9):
        raise ValueError('Use the supplied updated data/standard/age_stand.csv; legacy weights are incompatible with the manuscript ASRs')
    return std


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ['burden', 'population', 'wpp', 'standard', 'out']:
        p.add_argument('--' + key, required=True, type=Path)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--risk-workbook', type=Path)
    g.add_argument('--risk-csv', type=Path, nargs='+')
    args = p.parse_args()
    std=validate_standard(args.standard)
    args.out.mkdir(parents=True, exist_ok=True)
    bd_raw = pd.read_csv(args.burden)
    bd = bd_raw.rename(columns=RENAME)
    if 'location_name' in bd:
        bd = bd[bd.location_name.eq('China')]
    bd = bd[bd.cause.isin(CAUSES) & bd.measure.isin(MEASURES) &
            bd.metric.eq('Number') & bd.age.isin(AGES) & bd.sex.isin(SEXES) &
            bd.year.between(1990, 2023)]
    keys = ['cause', 'measure', 'sex', 'year', 'age']
    require_unique(bd, keys, 'Burden')
    bd = bd[keys + ['val', 'upper', 'lower']].rename(columns={
        'val': 'cases', 'upper': 'cases_upper', 'lower': 'cases_lower'})
    pop = pd.read_csv(args.population).rename(columns=RENAME)
    if 'location_name' in pop:
        pop = pop[pop.location_name.eq('China')]
    if 'metric' in pop:
        pop = pop[pop.metric.eq('Number')]
    if 'pop' not in pop:
        pop = pop.rename(columns={'val': 'pop'})
    pop = pop[pop.year.between(1990, 2023) & pop.age.isin(AGES) & pop.sex.isin(SEXES)]
    pop = pop[['sex', 'age', 'year', 'pop']]
    require_unique(pop, ['sex', 'age', 'year'], 'Historical population')
    if len(pop) != 34 * 20 * 3:
        raise ValueError('Historical population must contain 1990-2023 x 20 ages x 3 sexes')
    chunks = []
    for chunk in pd.read_csv(args.wpp, chunksize=250000, usecols=[
            'LocID', 'Time', 'VarID', 'AgeGrpStart', 'PopMale', 'PopFemale']):
        selected = chunk[chunk.LocID.eq(156) & chunk.Time.between(2023, 2050) &
                         chunk.VarID.eq(2)].copy()
        if len(selected):
            chunks.append(selected)
    if not chunks:
        raise ValueError('WPP medium-variant China rows (LocID=156, VarID=2) absent')
    raw_wpp = pd.concat(chunks, ignore_index=True)
    require_unique(raw_wpp, ['Time', 'AgeGrpStart'], 'WPP')
    raw_wpp['age_start'] = raw_wpp.AgeGrpStart.clip(upper=95).astype(int)
    raw_wpp = raw_wpp.groupby(['Time', 'age_start'], as_index=False)[['PopMale', 'PopFemale']].sum()
    frames = []
    for sex, col in [('Male', 'PopMale'), ('Female', 'PopFemale')]:
        x = raw_wpp[['Time', 'age_start', col]].rename(columns={'Time': 'year', col: 'wpp_people'})
        x['wpp_people'] *= 1000
        x['sex'] = sex
        frames.append(x)
    wpp = pd.concat(frames, ignore_index=True)
    age_map = dict(zip(range(0, 100, 5), AGES))
    wpp['age'] = wpp.age_start.map(age_map)
    denominator = wpp[wpp.year.eq(2023)][['sex', 'age', 'wpp_people']].rename(
        columns={'wpp_people': 'wpp_2023'})
    anchor = pop[pop.year.eq(2023) & pop.sex.isin(['Male', 'Female'])][['sex', 'age', 'pop']].rename(
        columns={'pop': 'gbd_2023'})
    wpp = wpp.merge(denominator, on=['sex', 'age'], validate='many_to_one').merge(
        anchor, on=['sex', 'age'], validate='many_to_one')
    if len(wpp) != 28 * 20 * 2 or wpp[['wpp_people', 'wpp_2023', 'gbd_2023']].isna().any().any():
        raise ValueError('Incomplete WPP 2023-2050/GBD 2023 anchor')
    wpp['pop'] = wpp.gbd_2023 * wpp.wpp_people / wpp.wpp_2023
    future = wpp[wpp.year.ge(2024)][['sex', 'age', 'year', 'pop']]
    both = future.groupby(['age', 'year'], as_index=False)['pop'].sum()
    both['sex'] = 'Both'
    future = pd.concat([future, both[future.columns]], ignore_index=True)
    population = pd.concat([pop, future], ignore_index=True)
    grid = pd.MultiIndex.from_product([CAUSES, MEASURES, SEXES, range(1990, 2051), AGES],
                                     names=keys).to_frame(index=False)
    grid = grid.merge(bd, on=keys, how='left', validate='one_to_one').merge(
        population, on=['sex', 'age', 'year'], how='left', validate='many_to_one')
    grid['age_start'] = grid.age.map({a: i*5 for i, a in enumerate(AGES)})
    grid = grid.sort_values(['cause', 'measure', 'sex', 'year', 'age_start']).reset_index(drop=True)
    if grid[grid.year.le(2023)].cases.isna().any() or grid['pop'].isna().any() or (grid['pop'] <= 0).any():
        raise ValueError('Missing historical counts or nonpositive/missing population')
    if args.risk_workbook:
        risk_raw = pd.concat([pd.read_excel(args.risk_workbook, sheet_name=s)
                              for s in ['Metabolic risks', 'High FPG', 'High BMI']], ignore_index=True)
    else:
        risk_raw = pd.concat([pd.read_csv(f) for f in args.risk_csv], ignore_index=True)
    risk = risk_raw.rename(columns=RENAME)
    if 'location_name' in risk:
        risk = risk[risk.location_name.eq('China')]
    risk = risk[risk.cause.eq(CAUSES[0]) & risk.rei.isin(RISKS) &
                risk.measure.eq(MEASURES[0]) & risk.sex.isin(SEXES) & risk.year.between(1990, 2023)]
    require_unique(risk, ['rei', 'cause', 'measure', 'metric', 'sex', 'age', 'year'], 'Risk')
    risk = risk[['rei', 'cause', 'measure', 'metric', 'sex', 'age', 'year', 'val', 'upper', 'lower']]
    paf = risk[risk.metric.eq('Percent') & risk.age.isin(AGES[8:])]
    if len(paf) != 3 * 3 * 12 * 34 or paf.val.abs().max() > 1:
        raise ValueError('PAFs must cover three risks x three sexes x 12 ages x 34 years, as fractions not 0-100')
    grid.to_csv(args.out / 'model_inputs_bapc_method3.csv', index=False)
    risk.to_csv(args.out / 'model_inputs_scenario_ADOD_metabolic.csv', index=False)
    std.to_csv(args.out / 'age_stand.csv', index=False)
    # Four-factor Figure 5 inputs retain source schema and hierarchy IDs.
    fig5_pop = pop.rename(columns={'sex': 'sex_name', 'age': 'age_name', 'pop': 'val'})
    fig5_pop['location_name'] = 'China'
    fig5_pop['metric_name'] = 'Number'
    fig5_pop.to_csv(args.out / 'Pop_China_1990-2023.csv', index=False)
    bd_raw.to_csv(args.out / '1990-2023_ns.csv', index=False)
    if args.risk_csv:
        for i, f in enumerate(args.risk_csv, 1):
            pd.read_csv(f).to_csv(args.out / f'Rf_{i:02}.csv', index=False)
    add = future.pivot(index=['age', 'year'], columns='sex', values='pop')
    add_error = float((add.Both - add.Male - add.Female).abs().max())
    if add_error > 1e-3:
        raise ValueError('Both-sex additivity failed')
    sources = [args.burden, args.population, args.wpp, args.standard] + (
        [args.risk_workbook] if args.risk_workbook else args.risk_csv)
    metadata = {'method': 'GBD2023 anchor x WPP2024 age-sex relative trajectory',
                'source_sha256': {str(f.resolve()): digest(f) for f in sources},
                'output_sha256': {f.name: digest(f) for f in args.out.glob('*.csv')},
                'projection_rows': len(grid), 'risk_rows': len(risk),
                'Both_minus_Male_Female_max_people': add_error,
                'download_dates': 'Not recoverable from existing source files; record when downloading anew'}
    (args.out / 'input_manifest.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    # Preserve IDs as an auditable lookup rather than inventing undocumented IDs.
    lookups = []
    for source in [bd_raw, risk_raw]:
        for label in ['cause', 'measure', 'metric', 'sex', 'age', 'rei', 'location']:
            pair = [label + '_id', label + '_name']
            if set(pair).issubset(source.columns):
                x = source[pair].drop_duplicates().rename(columns={pair[0]: 'id', pair[1]: 'name'})
                x['dimension'] = label
                lookups.append(x)
    if lookups:
        pd.concat(lookups).drop_duplicates().to_csv(args.out / 'source_id_lookup.csv', index=False)
    metadata['output_sha256'] = {f.name: digest(f) for f in args.out.glob('*.csv')}
    (args.out / 'input_manifest.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    print(json.dumps(metadata, indent=2))


if __name__ == '__main__':
    main()
