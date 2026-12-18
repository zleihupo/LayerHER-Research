"""Compare hydrogen at matched neutral sulfur vacancies, not vacancy formation."""
from pathlib import Path
import csv,json,hashlib,re
from ase.io import read
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from verify_inputs import digest
assert digest()==Path('gdf/inputs.sha256').read_text()
source=Path('results/C01.cif')
slab=read(source)
sha=hashlib.sha256(source.read_bytes()).hexdigest()

def load(g,s,h):
    root=Path('vacancy' if h else 'triplet')
    key=f'{g}-{s}-{h}'
    r=json.loads((root/(key+'.json')).read_text())
    assert r['input_hash']==sha and r['name']==key and r['spin']==(1 if h else 2)
    assert r['grid_level']==g and r['cutoff_Ha']==100 and r['height_A']==h/100
    a=read(root/(key+'.cif'))
    target=slab.copy()
    del target[s-1]
    assert np.allclose(a.cell,target.cell) and np.array_equal(a.numbers[:11],target.numbers)
    assert np.allclose(a.positions[:11],target.positions) and len(a)==11+bool(h)
    if h:
        assert a[-1].symbol=='H' and np.allclose(a[-1].position[:2],slab[s-1].position[:2])
        assert abs(a[-1].z-slab[0].z-h/100)<1e-6
    log=(root/(key+'.txt')).read_text().splitlines()
    assert log[-1].startswith('RESULT '+key+' ') and log[-2].startswith('converged SCF energy')
    assert abs(float(log[-1].split()[-1])-r['energy_eV'])<1e-8
    return r['energy_eV'],float(re.search(r'<S\^2> = ([\d.]+)',log[-2])[1])

rows=[]
fig,ax=plt.subplots(1,2,figsize=(10,4.5),sharey=True,layout='constrained')
for g in (0,1):
    gas=json.loads(Path(f'gdf/{g}/H2.json').read_text())
    assert gas['grid_level']==g and gas['cutoff_Ha']==100
    for panel,s in zip(ax,(5,11)):
        e0,spin0=load(g,s,0)
        values=[]
        for h in (15,55,95,135,175):
            e,spin=load(g,s,h)
            de=e-e0-gas['energy_eV']/2
            values.append(de)
            rows.append([g,s,h/100,e,e0,gas['energy_eV'],de,spin,spin0])
        print(g,s,values)
        panel.plot([.15,.55,.95,1.35,1.75],values,'o-' if g else 'x--',color='#116567' if g else '#ac512c',label=f'Becke {g}')
        panel.set_title(f'S{s} vacancy')
        panel.set_xlabel('H height above metal plane (Å)')
        panel.set_xticks([.15,.55,.95,1.35,1.75])
        panel.axhline(0,c='#435667',lw=.7) if not g else None
        panel.legend(frameon=False)
if Path('vacancy/2-5-135.json').exists() and Path('triplet/2-5-0.json').exists():
    gas=json.loads(Path('gdf/2/H2.json').read_text())
    assert gas['grid_level']==2 and gas['cutoff_Ha']==100
    e0,spin0=load(2,5,0)
    e,spin=load(2,5,135)
    de=e-e0-gas['energy_eV']/2
    print('S5 grid 2',de)
    rows.append([2,5,1.35,e,e0,gas['energy_eV'],de,spin,spin0])
    ax[0].scatter(1.35,de,s=110,marker='*',color='#342f78',label='Becke 2',zorder=5)
    ax[0].legend(frameon=False)
ax[0].set_ylabel('Electronic adsorption energy (eV)')
fig.suptitle('C01   /   Fixed geometry, triplet vacancy reference',weight='bold')
fig.savefig('results/vacancy.png',dpi=160)
with open('results/vacancy.csv','w',newline='') as f:
    wr=csv.writer(f)
    wr.writerow('grid removed_S height_from_metal_A ads_eV vacancy_eV H2_eV delta_E_eV ads_S2 vacancy_S2'.split())
    wr.writerows(rows)

