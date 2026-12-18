"""Central differences; never substitute an unconverged energy."""
from screen_report import check,build,same_positions,out
from pathlib import Path
import numpy as np
import csv,json,hashlib,re
from ase.io import read
gas=json.loads((out/'thermal_check.json').read_text())['H2_eV']
rows=[]
summary=[]
for code in ['C03','C07']:
    _,e0,_,_=check(code,False)
    _,center,spin0,_=check(code,True)
    energies={}
    for folder,h,axes in [('probe',.08,'xyz'),('stepcheck',.04,'x')]:
        for axis in axes:
            for sign in 'pm':
                k=axis+sign
                key=code+'_'+k
                path=Path(folder)/key
                if not path.with_suffix('.json').exists():
                    print('Excluded',path)
                    continue
                geom=read(path.with_suffix('.cif'))
                ref=build(code,True)
                ref.positions[-1,'xyz'.index(axis)]+=h if sign=='p' else -h
                assert same_positions(geom,ref) and np.array_equal(geom.numbers,ref.numbers) and np.allclose(geom.cell,ref.cell)
                log=path.with_suffix('.txt').read_text().splitlines()
                record=json.loads(path.with_suffix('.json').read_text())
                assert record['parent']==hashlib.sha256((out/(code+'.cif')).read_bytes()).hexdigest()
                assert record['spin']==1 and record['cutoff_Ha']==100 and record['grid_level']==1
                e=record['energy_eV']
                assert log[-2].startswith('converged SCF energy') and abs(float(log[-1].split()[-1])-e)<1e-8
                s=float(re.search(r'<S\^2> = ([\d.]+)',log[-2])[1])
                energies[h,k]=e
                rows.append([code,k,h,e,e-center,e-e0-gas/2,s])
    def force(k,h):
        if (h,k+'m') not in energies or (h,k+'p') not in energies:return None
        return (energies[h,k+'m']-energies[h,k+'p'])/(2*h)
    f=[force('x',.04),force('y',.08),force('z',.08)]
    scheme='central'
    if f[0] is None and (.04,'xp') in energies and (.08,'xp') in energies:
        f[0]=(3*center-4*energies[.04,'xp']+energies[.08,'xp'])/.08
        scheme='forward_3pt'
    best=min(energies,key=energies.get)
    summary.append([code,center-e0-gas/2,*f,np.linalg.norm(f) if None not in f else None,force('x',.08),best[1],best[0],energies[best]-center,energies[best]-e0-gas/2,scheme])
    print(summary[-1])
for name,header,data in [('probe_points','id direction step_A total_eV shift_eV delta_E_eV spin2',rows),('probe_forces','id center_eV Fx_004 Fy_008 Fz_008 norm_eV_A Fx_008 best_direction step_A change_eV best_delta_E_eV x_scheme',summary)]:
    with open(out/(name+'.csv'),'w',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(data)


