"""Independent reconstruction of reported forces and vibrational correction."""
from pathlib import Path
from collections import Counter
import csv,json
import numpy as np
from scipy.constants import electron_volt,atomic_mass,hbar
from ase.data import atomic_masses
root=Path('results')
doc=json.loads((root/'candidate_thermo.json').read_text())
rows=list(csv.DictReader((root/'candidate_points.csv').open()))
E={r['key']:float(r['total_eV']) for r in rows}
assert len(E)==len(rows)==6+13*len(doc['steps'])
kT=8.617333262145e-5*doc['T_K']
for r in doc['steps']:
    tag=r['id']+'_'+r['stage']
    h=r['h_A']
    force=[]
    H=np.zeros((3,3))
    for i,k in enumerate('xyz'):
        force.append((E[tag+k+'m']-E[tag+k+'p'])/(2*h))
        H[i,i]=(E[tag+k+'p']+E[tag+k+'m']-2*E[tag])/h**2
    for i,j in ((0,1),(1,2),(0,2)):
        a,b='xyz'[i],'xyz'[j]
        v=sum(E[tag+a+b+s]-E[tag+a+s]-E[tag+b+s]+E[tag] for s in 'pm')
        H[i,j]=H[j,i]=v/(2*h*h)
    assert np.max(np.abs(H-r['Hessian']))<1e-6
    assert abs(np.linalg.norm(force)-r['norm_eV_A'])<1e-7
    eig=np.linalg.eigvalsh(H)
    if min(eig)>0 and np.linalg.norm(force)<.05:
        q=hbar*np.sqrt(eig*1e20/(atomic_masses[1]*atomic_mass*electron_volt))
        F=np.sum(q/2+kT*np.log1p(-np.exp(-q/kT)))
        rec=json.loads(Path('screen/'+r['id']+'_bare.json').read_text())
        estimated=E[tag]-rec['energy_eV']+F-.5*(doc['gas_eV']+doc['gas_corr_eV'])
        assert abs(estimated-r['conditional_dG_eV'])<1e-6
        print(tag,'verified',estimated)
    else:assert r['conditional_dG_eV'] is None
print('Audited samples',len(rows),Counter(p['key'][:3] for p in rows))
