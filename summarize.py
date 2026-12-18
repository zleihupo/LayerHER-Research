"""Summarize fixed-geometry adsorption energies from converged PySCF runs."""
from pathlib import Path
import json,csv,math
from ase.io import read
import numpy as np
from verify_inputs import digest
if digest()!=Path('gdf/inputs.sha256').read_text():raise ValueError('DFT input mismatch')
rows=[]
for folder in sorted(Path('gdf').iterdir()):
    if not folder.is_dir(): continue
    for site in sorted(folder.glob('C*_*.json')):
        name=site.stem
        slab=name.split('_')[0]
        clean=read('results/'+slab+'.cif')
        ads=read('adsorption/'+name+'.cif')
        assert ads[-1].symbol=='H' and list(ads.numbers[:-1])==list(clean.numbers)
        assert np.allclose(ads.cell,clean.cell) and np.allclose(ads.positions[:-1],clean.positions)
        es=[]
        for key in [name,slab,'H2']:
            r=json.loads((folder/(key+'.json')).read_text())
            assert r['name']==key and r['grid_level']==int(folder.name) and r['cutoff_Ha']==100
            assert math.isfinite(r['energy_eV'])
            es.append(r['energy_eV'])
        value=es[0]-es[1]-es[2]/2
        rows.append([name,folder.name,*es,value])
        print(name,folder.name,round(value,6))
if not rows:raise RuntimeError('No complete adsorption triplet')
with open('results/dft_single_points.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow('site Becke_level adsorbed_eV clean_eV H2_eV delta_E_eV'.split())
    w.writerows(rows)

