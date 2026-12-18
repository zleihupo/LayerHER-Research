"""Audit all sampled coordinates and reconstruct H-only energy, force and spectrum."""
from rot_symmetric import *
from coverage_sites import save,out
from ase.io import write,read
from ase.data import atomic_masses
from scipy.constants import hbar,electron_volt,atomic_mass
import re,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
gas=json.loads((out/'candidate_thermo.json').read_text())
def verify(name,offset):
    rec=json.loads((folder/(name+'.json')).read_text())
    assert rec['name']==name and rec['spin']==1 and rec['grid_level']==1 and rec['cutoff_Ha']==100
    assert np.max(abs(point(name)-offset))<1e-7
    if 'reused_from' in rec:
        source=rec['reused_from']
        assert abs(energy(source)-energy(name))<1e-10 and np.allclose(point(source),offset)
    lines=(folder/(name+'.txt')).read_text().splitlines()
    assert lines[-2].startswith('converged SCF energy') and lines[-1].startswith('RESULT '+name+' ')
    assert abs(float(lines[-1].split()[-1])-energy(name))<1e-8
    n=next(s for s in reversed(lines) if s.startswith('nelec by numeric'))
    assert abs(sum(np.fromstring(n.split('[')[1].split(']')[0],sep=' '))-99)<.05
    return float(re.search(r'<S\^2> = ([\d.]+)',lines[-2])[1])
def thermo(w,e):
    q=hbar*np.sqrt(w*1e20/(atomic_masses[1]*atomic_mass*electron_volt))
    kT=8.617333262145e-5*gas['T_K']
    return e+np.sum(q/2+kT*np.log1p(-np.exp(-q/kT)))-.5*gas['gas_corr_eV']
def report():
    history=[];rows=[]
    for key in keys:
        code,k=key.split('_')
        for i,u in zip('xyz',np.eye(3)):verify(key+'_'+i,h*u)
        bare=json.loads(Path('screen',code+'_bare.json').read_text())['energy_eV']
        e0=energy(key)-bare-.5*gas['gas_eV']
        for tag in 'ABCDEFG':
            q=key+'_'+tag
            if not (folder/(q+'.json')).exists():break
            s=verify(q,step(key) if tag=='A' else proposal(key,chr(ord(tag)-1)))
            for n,x in probes(key,tag)+mixed(key,tag):verify(n,x)
            e=energy(q)-bare-.5*gas['gas_eV']
            f=np.linalg.norm(inspect(key,tag)[0])
            w=np.linalg.eigvalsh(curvature(key,tag))
            coarse=min(w)
            symmetric=all((folder/(n+'.json')).exists() for n,x in reverse(key,tag))
            if symmetric:
                for n,x in reverse(key,tag):verify(n,x)
                w=np.linalg.eigvalsh(centered(key,tag))
            success=symmetric and f<.05 and min(w)>0 and e<e0
            a=geometry(code,int(k))
            a.positions[-1]+=point(q)
            origin=read(f'opt/{code}_B.cif')
            assert np.allclose(origin.positions[:-1],a.positions[:-1],atol=1e-5)
            d=np.linalg.norm(a.positions[-1]-origin.positions[-1])
            dist,j=min((a.get_distance(-1,j,mic=True),j) for j in range(11))
            row=dict(id=code,deg=int(k)*120,stage=tag,nearest=a[j].symbol,H_move_A=np.linalg.norm(point(q)),H_from_0_A=d,
                frozen_eV=e0,updated_eV=e,force_eV_A=f,symmetric=symmetric,one_sided_min=coarse,lambda1=w[0],lambda2=w[1],lambda3=w[2],spin2=s,
                passed=bool(success),conditional_dG_eV=thermo(w,e) if success else None)
            history.append(row)
        if not row['passed']: raise RuntimeError('Incomplete '+key)
        write(out/(key+'_updated.cif'),a)
        rows.append(row)
    save('rot_steps.csv',history);save('rot_results.csv',rows)
    return rows
def plot(rows):
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.7),gridspec_kw={'width_ratios':[1.55,1]})
    for i,r in enumerate(rows):
        a,b=r['frozen_eV'],r['updated_eV']
        ax.plot([a,b],[i,i],c='#bac9d6',lw=2)
        ax.scatter(a,i,facecolors='white',edgecolors='#54677a',s=64,label='Initial' if not i else None)
        ax.scatter(b,i,c='#097c76' if r['passed'] else '#c97916',s=45,zorder=3)
        ax.text(b-.025,i,f'{b:+.3f}',ha='right',va='center',fontsize=10)
    ax.set_yticks(range(4),[f"{r['id']}   {r['deg']}°  {r['nearest']}" for r in rows])
    ax.set_ylim(3.6,-.7);ax.set_xlim(-.86,.07)
    ax.set_title('Hydrogen displacement',loc='left',weight='bold',pad=15)
    ax.set_xlabel('Adsorption energy ΔE (eV)')
    ax.text(0,-.22,'Open = initial    Teal = passed    Amber = unresolved',transform=ax.transAxes,fontsize=9)
    vals=list(csv.DictReader(open(out/'star_scores.csv')))
    for j,color in enumerate(['#8da5b7','#097c76']):
        bars=bx.bar(np.arange(2)+.32*(j-.5),[float(r['MAE_eV']) for r in vals[2*j:2*j+2]],.31,color=color,label=['No angle','With angle'][j])
        bx.bar_label(bars,fmt='%.3f',padding=3)
    bx.set_ylim(0,.39);bx.set_xticks([0,1],['Composition','Rotation Δ'])
    bx.set_title('Prediction MAE (eV)',loc='left',weight='bold',pad=15)
    bx.legend(frameon=False,ncol=2,fontsize=9)
    for a in (ax,bx):a.spines[['top','right','left']].set_visible(False)
    fig.tight_layout();fig.subplots_adjust(bottom=.23);fig.savefig(out/'rot_graph.png',dpi=155)
if __name__=='__main__':plot(report())

