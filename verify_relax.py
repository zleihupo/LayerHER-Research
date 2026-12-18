"""Verify the delivered H-only report independently from its JSON."""
import csv,json,math
from pathlib import Path
from ase.io import read
import numpy as np
p=Path('results')
r=json.loads((p/'H_only.json').read_text())
index={row['id']:row for row in csv.DictReader((p/'relax.csv').open())}
assert len(index)==1+len(list(Path('relax').glob('*.json')))
for step in r['steps']:
    tag=step['label']
    h=step['step_A']
    force=[(float(index[tag+d+'m']['total_eV'])-float(index[tag+d+'p']['total_eV']))/(2*h) for d in 'xyz']
    assert np.allclose(force,step['hydrogen_force_eV_A'])
    assert abs(np.linalg.norm(force)-step['norm_eV_A'])<1e-7
    assert np.all(np.linalg.eigvalsh(step['Hessian_eV_A2'])>0)
    print(tag,round(step['delta_E_eV'],6),round(step['norm_eV_A'],5))
q=np.array(step['quanta_eV'])
kT=8.617333262e-5*r['T_K']
fv=sum(q/2+kT*np.log1p(-np.exp(-q/kT)))
calc=step['energy_eV']-r['bare_eV']+fv-(r['gas_eV']+r['gas_correction_eV'])/2
assert abs(calc-r['conditional_delta_G_eV'])<1e-6
assert step['norm_eV_A']<.05
print('Verified',calc,len(index)-1,'new calculations')
