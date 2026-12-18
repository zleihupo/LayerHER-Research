from fine_opt import *
from coverage_sites import save,out
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def audit(k,i,x):
    f=record(k)
    r=json.loads(f.with_suffix('.json').read_text())
    assert r['name']==f.name and r['spin']==1 and r['cutoff_Ha']==100
    lv=3 if k.startswith(('g3_','check3')) else 2
    assert r['grid_level']==lv
    lines=f.with_suffix('.txt').read_text().splitlines()
    assert lines[-2].startswith('converged SCF energy') and lines[-1].startswith('RESULT '+f.name+' ')
    assert abs(float(lines[-1].split()[-1])-E(k))<1e-8
    num=next(s for s in reversed(lines) if s.startswith('nelec by numeric'))
    n=np.fromstring(num.split('[')[1].split(']')[0],sep=' ')
    assert len(n)==2 and abs(sum(n)-99)<.05
    a=read((root if k.startswith("g3_") or k==labels[0] else dest)/(k.removeprefix('g3_')+'.cif'))
    ref=state(i,*x)
    assert np.array_equal(a.numbers,ref.numbers) and np.allclose(a.cell,ref.cell)
    assert np.max(abs(a.positions-ref.positions))<1e-7
    return dict(name=k,level=lv,side=i,Mo_z=x[0],W_z=x[1],Hx=x[2],Hy=x[3],Hz=x[4],energy_eV=E(k),electrons=sum(n),spin2=float(re.search(r'<S\^2> = ([\d.]+)',lines[-2])[1]))
def compare():
    samples=initial()|initial_mixed()|propose()
    rows=[];data=[]
    for i,k in enumerate(labels):
        label=['Mo','W'][i]
        for s in ('','xm','xp'):samples['g3_'+k+s]=samples[k+s]
        for lev,get in [(1,energy),(2,E),(3,lambda s:E('g3_'+s))]:
            v=get(k)
            fx=(get(k+'xm')-get(k+'xp'))/.04
            data.append(dict(site=label,level=lev,total_eV=v,Hx_force=fx,curvature_x=(get(k+'xm')+get(k+'xp')-2*v)/.02**2))
        for key,lev,stage in [(k,1,'initial'),(k,2,'initial'),(f'a{i}',2,'trial')]:
            g,d=derivatives(key) if lev==1 else diff(key)
            w=np.linalg.eigvalsh(matrix(key) if lev==1 else full(key)) if stage=='initial' else None
            v=energy(k) if lev==1 else E(key)
            rows.append(dict(site=label,level=lev,stage=stage,energy_eV=v,step_change_meV=0 if stage=='initial' else 1000*(v-E(k)),F_Mo=-g[0],F_W=-g[1],F_Hx=-g[2],F_Hy=-g[3],F_Hz=-g[4],norm=np.linalg.norm(g),min_curvature=None if w is None else min(w)))
    verified=[audit(n,i,x) for n,(i,x) in samples.items()]
    save('grid_audit.csv',verified)
    save('grid_force.csv',rows)
    save('grid_x.csv',data)
    fig,(a,b)=plt.subplots(1,2,figsize=(10.8,4.3))
    for j,(color,site) in enumerate([('#0f766e','Mo'),('#a85d23','W')]):
        bars=a.bar(np.arange(3)+.32*(j-.5),[r['norm'] for r in rows if r['site']==site],.31,label='Near '+site,color=color)
        a.bar_label(bars,fmt='%.3f',fontsize=9,padding=3)
        b.plot([1,2,3],[r['Hx_force'] for r in data if r['site']==site],'o-',label='Near '+site,color=color,lw=2)
    a.axhline(.05,color='#64748b',ls='--',lw=1)
    a.set_xticks([0,1,2],['Grid 1','Grid 2','Grid 2 + step'])
    a.set_ylim(0,max(.25,max(r['norm'] for r in rows)*1.35))
    b.set_xticks([1,2,3]);b.set_xlabel('Becke grid level')
    b.axhline(0,color='#64748b',lw=1)
    a.set_title('Five-coordinate force norm (eV/Å)',loc='left',weight='bold')
    b.set_title('H x-force at fixed geometry (eV/Å)',loc='left',weight='bold')
    for ax in (a,b):ax.spines[['top','right']].set_visible(False)
    a.legend(ncol=2,frameon=False)
    fig.tight_layout(pad=1.5);fig.savefig(out/'grid_force.png',dpi=160)
if __name__=='__main__':compare()
