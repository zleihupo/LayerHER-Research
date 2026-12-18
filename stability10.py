"""Restricted energy envelope and relative sulfur removal energies."""
import json,csv,hashlib
from pathlib import Path
from ase.io import read
import numpy as np
from scipy.optimize import linprog
from screen_report import check
out=Path('results')
root=Path('parents')
codes=[f'C{i:02d}' for i in range(1,13)]
ends=['MoS2','MoSe2','WS2','WSe2']
def parent(k):
    p=out/(k+'.cif')
    a=read(p)
    stem='damp' if k=='MoS2' else k
    r=json.loads((root/(stem+'.json')).read_text())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256']
    assert r['spin']==0 and r['grid_level']==1 and r['cutoff_Ha']==100 and r['name']==k
    log=(root/(stem+'.txt')).read_text().splitlines()
    assert log[-2].startswith('converged SCF energy') and abs(float(log[-1].split()[-1])-r['energy_eV'])<1e-7
    n=float(next(l for l in reversed(log) if l.startswith('nelec by numeric')).split('=')[-1])
    assert abs(n-104)<.05
    sym=a.get_chemical_symbols()
    assert len(a)==12 and sum(sym.count(e) for e in ('Mo','W'))==4
    return [sym.count('W')/4,sym.count('Se')/8,r['energy_eV']]
def envelope(X,E,x):
    A=np.vstack([X.T,np.ones(len(X))])
    b=np.r_[x,1.]
    res=linprog(E,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    assert res.success and np.allclose(A@res.x,b,atol=1e-8)
    return res.fun,res.x
if __name__=='__main__':
    ids=codes+ends
    data=np.array([parent(k) for k in ids])
    X,E=data[:,:2],data[:,2]
    assert np.array_equal(X[-4:],[[0,0],[0,1],[1,0],[1,1]])
    bare=np.array([check(k,False)[1] for k in codes])
    diff=bare-E[:12]
    with open(out/'stability10.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('id W Se E_parent_eV E_defect_eV removal_delta_vs_C01_eV binary_diff_meV_atom restricted_gap_meV_atom reference_mixture'.split())
        for i,k in enumerate(codes):
            emix,_=envelope(X[-4:],E[-4:],X[i])
            emin,weights=envelope(X,E,X[i])
            assert emin<=min(E[i],emix)+1e-7
            parts=' + '.join(f'{v:.6f}*{key}' for v,key in zip(weights,ids) if v>1e-8)
            w.writerow([k,*X[i],E[i],bare[i],diff[i]-diff[0],(E[i]-emix)*1000/12,max(0,E[i]-emin)*1000/12,parts])


