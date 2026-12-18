"""Analyze frozen vacancy probes. No vibrational corrections are transferred."""
from coverage_sites import save,out
from directions import geometry,root
from screen_report import check,same_positions
from ase.io import read
import numpy as np,json,csv,re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def energy(key):
    r=json.loads((root/(key+'.json')).read_text())
    assert r['name']==key and (r['spin'],r['grid_level'],r['cutoff_Ha'])==(1,1,100)
    lines=(root/(key+'.txt')).read_text().splitlines()
    assert lines[-2].startswith('converged SCF energy') and lines[-1].startswith('RESULT '+key+' ')
    assert abs(float(lines[-1].split()[-1])-r['energy_eV'])<1e-8
    num=next(s for s in reversed(lines) if s.startswith('nelec by numeric'))
    n=np.fromstring(num.split('[')[1].split(']')[0],sep=' ')
    assert len(n)==2 and abs(sum(n)-99)<.05
    return r['energy_eV'],float(re.search(r'<S\^2> = ([\d.]+)',lines[-2])[1])
gas=json.loads((out/'thermal_check.json').read_text())['H2_eV']
shift=json.loads((out/'direction_model.json').read_text())['within_site_W_minus_Mo_eV']
rows=[];summary=[]
for code in ['C03','C07']:
    bare,e0,*_=check(code,False)
    a0,e1,s0,_=check(code,True)
    group=[]
    for k in range(3):
        key=f'{code}_{k}'
        a=geometry(code,k)
        ref=read(root/(key+'.cif')) if k else a0
        assert np.array_equal(a.numbers,ref.numbers) and same_positions(a,ref)
        assert same_positions(a[:-1],bare) and np.allclose(a.cell,ref.cell)
        e,s=energy(key) if k else (e1,s0)
        d,j=min((a.get_distance(-1,j,mic=True),j) for j in range(11))
        assert a[j].symbol in ('Mo','W')
        de=e-e0-gas/2
        repeat=key in ['C07_0','C07_1','C07_2','C03_1']
        er,sr=energy(key+'_repeat') if repeat else (None,None)
        row=dict(id=code,rotation_deg=k*120,parent_metal_index=j+1+(j>=4),nearest=a[j].symbol,d_A=d,Se_around_metal=sum(x.symbol=="Se" and a.get_distance(j,x.index,mic=True)<2.8 for x in a),
            delta_E_eV=de,spin2=s,repeat_delta_E_eV=er-e0-gas/2 if repeat else None,repeat_spin2=sr,
            repeat_change_eV=er-e if repeat else None,anchored_ridge_eV=e1-e0-gas/2+shift*(a[j].symbol=='W'))
        group.append(row);rows.append(row)
    assert len({r['parent_metal_index'] for r in group})==3
    assert np.ptp([r['d_A'] for r in group])<1e-7
    mo=[r['delta_E_eV'] for r in group if r['nearest']=='Mo']
    w,=[r['delta_E_eV'] for r in group if r['nearest']=='W']
    assert len(mo)==2
    summary.append(dict(id=code,span_eV=np.ptp(mo+[w]),Mo_split_eV=np.ptp(mo),W_minus_mean_Mo_eV=w-np.mean(mo),
        W_minus_original_eV=w-mo[0],ridge_W_minus_original_eV=shift,MAE_floor_same_Mo_eV=np.ptp(mo)/2))
save('direction_test.csv',rows);save('direction_summary.csv',summary)
fig,ax=plt.subplots(figsize=(9,4.5))
for i,r in enumerate(rows):
    v=r['delta_E_eV'];u=r['repeat_delta_E_eV']
    ax.hlines(i,v,0,color='#ccd6df',lw=2)
    ax.scatter(v,i,c='#1b827e' if r['nearest']=='Mo' else '#7359b9',s=96,zorder=4)
    if u is not None:ax.scatter(u,i,marker='|',c='#102840',s=280,zorder=5,label='Second SCF start' if i==1 else None)
    ax.text(v-.016,i,f'{v:+.3f}',ha='right',va='center',fontsize=10)
ax.set_yticks(range(6),[r['id']+'    '+str(r['rotation_deg'])+'°   '+r['nearest'] for r in rows])
ax.set_ylim(5.65,-.65);ax.set_xlim(-.78,.12)
ax.axhline(2.5,color='#d9e0e8');ax.axvline(0,ls='--',color='#64748b',lw=1)
ax.spines[['top','right','left']].set_visible(False)
ax.set_title('One sulfur vacancy, three hydrogen directions',loc='left',weight='bold',fontsize=16,pad=16)
ax.set_xlabel('Fixed-geometry adsorption energy ΔE (eV)')
ax.legend(loc='upper left',frameon=False)
fig.tight_layout();fig.savefig(out/'direction_test.png',dpi=175)
