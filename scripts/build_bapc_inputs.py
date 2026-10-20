"""Convert licensed-derived long inputs to complete BAPC year-by-age matrices."""
import argparse
import json
from pathlib import Path
import pandas as pd

AGES=['<5 years']+[f'{a}-{a+4} years' for a in range(5,95,5)]+['95+ years']
CAUSES={'ADOD':"Alzheimer's disease and other dementias",'PD':"Parkinson's disease"}

def build(long, standard, out):
    out.mkdir(parents=True,exist_ok=True)
    d=pd.read_csv(long)
    std=pd.read_csv(standard)
    def start(age):
        if age.startswith('<1') or age.startswith('1 to 4'): return 0
        return 95 if '95' in age else int(age.split()[0])
    std['age_start']=std.age.map(start)
    weights=std.groupby('age_start').std_population.sum().reindex(range(0,100,5))
    if weights.isna().any() or (weights<=0).any(): raise ValueError('Invalid standard')
    pd.DataFrame({'age':AGES,'std_population':weights.to_numpy()}).to_csv(out/'std_pop_20.csv',index=False)
    for sex in ['Both','Female','Male']:
        pop=d[d.sex.eq(sex)][['year','age','pop']].drop_duplicates()
        if pop.duplicated(['year','age']).any(): raise ValueError('Conflicting populations')
        pop=pop.pivot(index='year',columns='age',values='pop').reindex(index=range(1990,2051),columns=AGES)
        if pop.isna().any().any() or (pop<=0).any().any(): raise ValueError('Incomplete population')
        pop.to_csv(out/f'pop_{sex}.csv')
        for key,cause in CAUSES.items():
            cases=d[d.sex.eq(sex)&d.cause.eq(cause)&d.measure.eq('Prevalence')&d.year.le(2023)]
            if cases.duplicated(['year','age']).any(): raise ValueError('Duplicate case keys')
            cases=cases.pivot(index='year',columns='age',values='cases').reindex(index=range(1990,2024),columns=AGES)
            if cases.isna().any().any() or (cases<0).any().any(): raise ValueError('Incomplete cases')
            cases.to_csv(out/f'cases_{key}_Prevalence_{sex}.csv')
    print(json.dumps({'population_years':61,'case_years':34,'ages':20,'sexes':3,'files':10}))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--long',type=Path,default=Path('data/derived/model_inputs_bapc_method3.csv'))
    p.add_argument('--standard',type=Path,default=Path('data/derived/age_stand.csv'))
    p.add_argument('--out',type=Path,default=Path('data/derived/bapc'))
    a=p.parse_args();build(a.long,a.standard,a.out)
