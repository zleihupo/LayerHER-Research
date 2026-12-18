"""Validated energy, force and hydrogen-only harmonic report for C03 / C07."""
from optimize9 import *
from screen_report import check,same_positions,out
from ase.io import read
from ase.thermochemistry import HarmonicThermo
from scipy.constants import atomic_mass,hbar,c,electron_volt
import re
import matplotlib.pyplot as plt
thermal=json.loads((out/'thermal_check.json').read_text())
T=thermal['T_K']
ref=thermal['H2_eV']
samples=[]
summaries=[]
for code in codes:
    base,e0,_,_=check(code,False)
    a,e1,_,_=check(code,True)
    assert same_positions(base,a[:-1])
    zero=e0+ref/2
    def audit(key,expected):
        path=root/key
        b=read(path.with_suffix('.cif'))
        refgeom=a.copy()
        shift,energy=record(key)
        assert np.allclose(shift,expected,atol=1e-6)
        refgeom.positions[-1]+=shift
        assert np.array_equal(b.numbers,a.numbers) and np.allclose(a.cell,b.cell) and same_positions(b,refgeom)
        obj=json.loads(path.with_suffix('.json').read_text())
        assert obj['name']==key and obj['grid_level']==1 and obj['cutoff_Ha']==100 and obj['spin']==1
        log=path.with_suffix('.txt').read_text().splitlines()
        assert log[-2].startswith('converged SCF energy') and log[-1].startswith('RESULT '+key+' ')
        assert abs(float(log[-1].split()[-1])-energy)<1e-7
        spin2=float(re.search(r'<S\^2> = ([\d.]+)',log[-2])[1])
        n=np.fromstring(next(v for v in reversed(log) if v.startswith('nelec by numeric')).split('[')[1].split(']')[0],sep=' ')
        assert abs(sum(n)-99)<.05
        samples.append([key,*shift,energy,energy-zero,energy-e1,spin2,sum(n)])
    for name,x in initial().items():
        if name.startswith(code):audit(name,x)
    for stage,h in sizes.items():
        tag=code+'_'+stage
        if not (root/(tag+'.json')).exists():continue
        x,e=record(tag)
        assert np.allclose(plan(code,stage),x,atol=2e-6)
        for name,shift in stencil(tag,x,h).items():audit(name,shift)
        f=force(tag,h)
        K=hessian(tag,h)
        eig=np.linalg.eigvalsh(K)
        r=dict(id=code,stage=stage,h_A=h,shift_A=x.tolist(),initial_Eads=e1-zero,Eads_eV=e-zero,
               force=f.tolist(),norm_eV_A=np.linalg.norm(f),Hessian=K.tolist(),curvatures_eV_A2=eig.tolist(),
               positive=bool(min(eig)>0),Fvib_eV=None,conditional_dG_eV=None)
        if min(eig)>0 and np.linalg.norm(f)<.05:
            q=hbar*np.sqrt(eig*electron_volt*1e20/(atomic_mass*a.get_masses()[-1]))/electron_volt
            fv=HarmonicThermo(q).get_helmholtz_energy(T,verbose=False)
            corr=fv-.5*thermal['H2_G_minus_E_eV']
            r.update(frequencies_cm1=(q*electron_volt/(2*np.pi*hbar*c*100)).tolist(),ZPE_eV=float(q.sum()/2),
                     Fvib_eV=fv,correction_eV=corr,conditional_dG_eV=e-zero+corr)
        summaries.append(r)
        print(tag,r['Eads_eV'],r['norm_eV_A'],eig,r['conditional_dG_eV'])
with open(out/'candidate_points.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow('key dx_A dy_A dz_A total_eV Eads_eV change_eV spin_squared integrated_electrons'.split())
    w.writerows(samples)
(out/'candidate_thermo.json').write_text(json.dumps(dict(method='Frozen host, H only. Not full slab free energies.',T_K=T,
    P_Pa=thermal['pressure_Pa'],gas_eV=ref,gas_corr_eV=thermal['H2_G_minus_E_eV'],steps=summaries),indent=2))
# Compare electronic energies and conditional estimates separately.
v7=json.loads((out/'H_only.json').read_text())
assert np.isclose(v7['gas_eV'],ref)
last=v7['steps'][-1]
final=[['C01','V7',last['delta_E_eV'],last['norm_eV_A'],*last['wavenumber_cm1'],last['Fvib_eV'],v7['conditional_delta_G_eV']]]
for code in codes:
    r=[q for q in summaries if q['id']==code][-1]
    final.append([code,r['stage'],r['Eads_eV'],r['norm_eV_A'],*r.get('frequencies_cm1',[None]*3),r['Fvib_eV'],r['conditional_dG_eV']])
with open(out/'H_comparison.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow('id last_stage delta_E_eV force_eV_A nu1_cm-1 nu2_cm-1 nu3_cm-1 H_Fvib_eV conditional_delta_G_eV'.split())
    w.writerows(final)
fig,axs=plt.subplots(1,2,figsize=(10.6,4.6),layout='constrained',gridspec_kw={'width_ratios':[1,1.3]})
ax,bx=axs
initial_forces={r['id']:float(r['norm_eV_A']) for r in csv.DictReader(open(out/'probe_forces.csv'))}
for code,color in zip(codes,['#165587','#be5625']):
    trace=[r for r in summaries if r['id']==code]
    ax.plot(['V8']+[r['stage'] for r in trace],[initial_forces[code]]+[r['norm_eV_A'] for r in trace],'-o',label=code,c=color)
ax.axhline(.05,ls='--',lw=1,color='#435563',label='0.05 cutoff')
ax.set_ylim(bottom=0)
ax.set_ylabel('H force magnitude (eV/Å)')
ax.set_title('Residual force',loc='left',weight='bold')
ax.legend(frameon=False,fontsize=9)
for j,row in enumerate(final):
    for k,(val,color,label) in enumerate([(row[2],'#718697','Electronic ΔE'),(row[-1],'#007767','H-only ΔG*')]):
        y=2-j+.16-.32*k
        if val is None:
            bx.text(.02,y,'Not estimated',va='center',color='#a74e27')
            continue
        bx.barh(y,val,height=.25,color=color,label=label if j==0 else None)
        bx.text(val+(.014 if val>=0 else -.014),y,f'{val:+.3f}',va='center',ha='left' if val>=0 else 'right',fontsize=9)
bx.axvline(0,c='#344957',lw=.8)
bx.set_xlim(-.81,.48)
bx.set_yticks([2,1,0],['C01','C03','C07'])
bx.set_xlabel('Energy per adsorbed H (eV)')
bx.set_title('Frozen host  /  298.15 K, 1 bar',loc='left',weight='bold')
bx.legend(frameon=False,fontsize=9,loc='lower left')
for chart in axs:chart.spines[['right','top']].set_visible(False)
fig.savefig(out/'H_comparison.png',dpi=160)
