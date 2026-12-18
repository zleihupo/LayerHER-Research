"""Audit S-vacancy comparisons without transferring any C01 vibrational correction."""
from screen import build,site,root
from pathlib import Path
from ase.io import read
import csv,json,hashlib,re
import numpy as np
from verify_inputs import digest
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path('results')
def same_positions(a,b):
    delta=a.get_scaled_positions(wrap=False)-b.get_scaled_positions(wrap=False)
    return np.max(np.abs((delta-np.rint(delta))@a.cell.array))<1e-6
def check(code,ads):
    if code=='C01':
        base=Path('relax/C' if ads else 'triplet/1-5-0')
    else:
        base=root/(code+('_H' if ads else '_bare'))
    rec=json.loads(base.with_suffix('.json').read_text())
    if code!='C01':
        assert rec['parent']==hashlib.sha256((out/(code+'.cif')).read_bytes()).hexdigest()
    expected=build(code,ads)
    a=read(base.with_suffix('.cif'))
    assert len(a)==11+ads and np.array_equal(a.numbers,expected.numbers)
    assert np.allclose(a.cell,expected.cell) and same_positions(a,expected)
    assert rec['spin']==(1 if ads else 2) and rec['cutoff_Ha']==100 and rec['grid_level']==1
    lines=base.with_suffix('.txt').read_text().splitlines()
    assert lines[-2].startswith('converged SCF energy') and lines[-1].startswith('RESULT ')
    assert abs(float(lines[-1].split()[-1])-rec['energy_eV'])<1e-8
    spin2=float(re.search(r'<S\^2> = ([\d.]+)',lines[-2])[1])
    num=next(s for s in reversed(lines) if s.startswith('nelec by numeric'))
    n=np.fromstring(num.split('[')[1].split(']')[0],sep=' ')
    assert len(n)==2 and abs(sum(n)-(98+ads))<.05
    return a,rec['energy_eV'],spin2,sum(n)
def collect():
    assert digest()==Path('gdf/inputs.sha256').read_text()
    gas=json.loads((out/'thermal_check.json').read_text())['H2_eV']
    ranking=list(csv.DictReader(open(out/'ranking.csv')))
    assert len(ranking)==len({r['id'] for r in ranking})==12
    rows=[]
    for old in ranking:
        code=old['id']
        p=read(out/(code+'.cif'))
        i=site(p)
        a,e0,s0,n0=check(code,False)
        b,e1,s1,n1=check(code,True)
        assert np.array_equal(a.numbers,b.numbers[:-1]) and same_positions(a,b[:-1])
        d,j=min((b.get_distance(-1,j,mic=True),j) for j in range(11))
        assert b[j].symbol in ('W','Mo') and 1.5<d<2
        neighbors=[m.symbol for m in p if m.symbol in ('Mo','W') and p.get_distance(i,m.index,mic=True)<2.8]
        assert len(neighbors)==3
        delta=e1-e0-gas/2
        rows.append(dict(id=code,parent=p.get_chemical_formula(),vacancy=a.get_chemical_formula(),
            removed_index=i+1,opposite=p[i+1].symbol,nearest=b[j].symbol,d_A=d,
            nearby_W=neighbors.count('W'),W=float(old['W_fraction']),Se=float(old['Se_fraction']),
            bare_eV=e0,ads_eV=e1,H2_eV=gas,delta_E_eV=delta,abs_eV=abs(delta),
            spin2_bare=s0,spin2_ads=s1,electrons_bare=n0,electrons_ads=n1,
            H_optimized=int(code=='C01')))
    return sorted(rows,key=lambda r:r['abs_eV'])
def save(rows):
    with open(out/'screen.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    fig,ax=plt.subplots(figsize=(9,6),layout='constrained')
    for i,r in enumerate(rows):
        v=r['delta_E_eV']
        color={'W':'#0d7067','Mo':'#b34c26'}[r['nearest']]
        ax.plot([0,v],[i,i],lw=3,color=color)
        ax.scatter(v,i,s=65,c=color,zorder=3)
        ax.annotate(f'{v:+.3f}',(v,i),xytext=((8 if v>0 else -8),0),textcoords='offset points',ha='left' if v>0 else 'right',va='center')
    ax.set_yticks(range(len(rows)),[r['id']+(' *' if r['H_optimized'] else '')+'    S'+str(r['removed_index'])+'   /   '+r['nearest'] for r in rows])
    ax.invert_yaxis()
    ax.axvline(0,color='#42536b',lw=1)
    ax.margins(x=.21)
    ax.set_xlabel('Electronic adsorption energy (eV)    •    * H position optimized for C01 only')
    ax.set_title('S vacancy   /   One configuration per parent, Becke 1',loc='left',weight='bold')
    ax.spines[['right','top','left']].set_visible(False)
    ax.grid(axis='x',alpha=.18)
    fig.savefig(out/'screen.png',dpi=155)
if __name__=='__main__':
    rows=collect()
    save(rows)
    for r in rows:print(r['id'],r['nearest'],round(r['delta_E_eV'],4))

