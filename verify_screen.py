"""Cross-check energy arithmetic and held-out errors using the archived CSVs."""
import csv,json,math
from pathlib import Path
from statistics import mean
out=Path('results')
def load(name):
    with open(out/(name+'.csv')) as f:return list(csv.DictReader(f))
rows=load('screen')
assert len(rows)==12 and [float(r['abs_eV']) for r in rows]==sorted(abs(float(r['delta_E_eV'])) for r in rows)
for r in rows:
    assert abs(float(r['ads_eV'])-float(r['bare_eV'])-.5*float(r['H2_eV'])-float(r['delta_E_eV']))<1e-7
    assert abs(float(r['electrons_ads'])-99)<.05 and abs(float(r['electrons_bare'])-98)<.05
assert abs(float(next(r for r in rows if r['id']=='C01')['delta_E_eV'])-json.loads((out/'H_only.json').read_text())['steps'][-1]['delta_E_eV'])<1e-8
oof=load('screen_oof')
for r in load('screen_cv'):
    group=[q for q in oof if q['subset']==r['subset'] and q['split']==r['holdout']]
    assert len(group)==int(r['n'])==len(set(q['held_out'] for q in group))
    errors=[float(q['truth_eV'])-float(q[r['method']]) for q in group]
    assert abs(mean(map(abs,errors))-float(r['MAE_eV']))<1e-8
    assert abs(math.sqrt(mean(e*e for e in errors))-float(r['RMSE_eV']))<1e-8
print('12 matched pairs and 18 validation summaries checked.')
