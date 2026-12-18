"""Audit C01 slab identity and recompute energies for every vertical scan."""
from pathlib import Path
import hashlib,json,csv
import numpy as np
from ase.io import read
from verify_inputs import digest
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

assert digest()==Path('gdf/inputs.sha256').read_text()
clean=read('results/C01.cif')
root=Path('height')
rows=[]
def load(path):
    return json.loads(path.read_text())
for level in (0,1):
    folder=Path('gdf')/str(level)
    slab,gas=[load(folder/(n+'.json')) for n in ('C01','H2')]
    files=[folder/'C01_S2.json',*sorted(root.glob(f'{level}-*.json'))]
    for path in files:
        r=load(path)
        site=int(r['name'].split('_S')[1])
        src=Path('adsorption')/(r['name']+'.cif')
        if path.parent==root:
            assert r['input_hash']==hashlib.sha256(src.read_bytes()).hexdigest()
            atoms=read(path.with_suffix('.cif'))
        else: atoms=read(src)
        assert atoms[-1].symbol=='H' and atoms[site-1].symbol=='S'
        assert np.array_equal(clean.numbers,atoms.numbers[:-1])
        assert np.allclose(clean.cell,atoms.cell) and np.allclose(clean.positions,atoms.positions[:-1])
        h=r.get('height_A',1.4)
        assert np.allclose(atoms[-1].position-atoms[site-1].position,[0,0,h])
        assert all(x['grid_level']==level and x['cutoff_Ha']==100 for x in (slab,gas,r))
        de=r['energy_eV']-slab['energy_eV']-gas['energy_eV']/2
        assert np.isfinite(de)
        rows.append((level,site,h,r['energy_eV'],slab['energy_eV'],gas['energy_eV'],de))
assert len(rows)==20 and len(set(r[:3] for r in rows))==20, 'Expected 20 distinct calculations'
rows.sort()
with open('results/height_scan.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow('grid site_index height_A ads_eV clean_eV H2_eV delta_E_eV'.split())
    w.writerows(rows)
a=np.array(rows)
fig,axes=plt.subplots(1,2,figsize=(10,4.6),layout='constrained')
for grid,style in [(0,'--'),(1,'-')]:
    data=a[a[:,0]==grid]
    fixed=data[data[:,2]==1.4]
    print(grid,'fixed',fixed[:,[1,-1]])
    axes[0].plot(range(len(fixed)),fixed[:,-1],marker='o',ls=style,color=['#8393ab','#125952'][grid],label=f'Grid {grid}')
    axes[0].set_xticks(range(len(fixed)),['S%d'%s for s in fixed[:,1]])
    for site,color in [(2,'#165774'),(5,'#b04722')]:
        scan=data[data[:,1]==site]
        print(grid,site,scan[:,[2,-1]])
        axes[1].plot(scan[:,2],scan[:,-1],ls=style,color=color,marker=['x','o'][grid],label=f'S{site} / grid {grid}')
axes[0].set_title('Four top sites at 1.40 Å')
axes[0].set_xlabel('Sulfur site (atom index)')
axes[1].set_title('Fixed slab, vertical displacement only')
axes[1].set_xlabel('S–H distance (Å)')
for ax in axes:
    ax.set_ylabel('Electronic adsorption energy (eV)')
    ax.grid(axis='y',alpha=.22)
    ax.legend(frameon=False,fontsize=8,ncol=2,loc='upper center')
    ax.set_ylim(1.45,1.79)
fig.suptitle('C01   /   Basal-plane hydrogen adsorption',weight='bold')
fig.savefig('results/height_scan.png',dpi=160)

