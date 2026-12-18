"""Recalculate conditional free-energy estimate and perform geometry checks."""
from newton_h import *
import csv
from ase.io import read
from ase.thermochemistry import HarmonicThermo
from scipy.constants import hbar,electron_volt,atomic_mass,c
from verify_inputs import digest
out=Path('results')
assert digest()==Path('gdf/inputs.sha256').read_text()
start=read('localH/tow.cif')
bare=read('triplet/1-5-0.cif')
assert np.allclose(start.positions[:-1],bare.positions)
assert np.array_equal(start.numbers[:-1],bare.numbers)
gas=json.loads((out/'thermal_check.json').read_text())
ref=json.loads(Path('triplet/1-5-0.json').read_text())
assert ref['spin']==2 and ref['grid_level']==1
base=ref['energy_eV']+.5*gas['H2_eV']
rows=[]
for name in ['start']+sorted(p.stem for p in root.glob('*.json')):
    path=Path('localH/tow') if name=='start' else root/name
    a=read(path.with_suffix('.cif'))
    pos,energy=data(name)
    r=json.loads(path.with_suffix('.json').read_text())
    assert r['spin']==1 and r['grid_level']==1 and r['cutoff_Ha']==100
    assert np.array_equal(a.numbers,start.numbers) and np.allclose(a.cell,start.cell)
    assert np.allclose(a.positions[:-1],start.positions[:-1]) and np.allclose(a.positions[-1]-start.positions[-1],pos)
    lines=path.with_suffix('.txt').read_text().splitlines()
    assert lines[-2].startswith('converged SCF energy') and abs(float(lines[-1].split()[-1])-energy)<1e-7
    rows.append([name,*pos,a[-1].z-a[0].z,a.get_distance(-1,8,mic=True),energy,energy-base,energy-data('start')[1]])
with open(out/'relax.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow('id dx_A dy_A dz_A height_A WH_A total_eV adsorption_eV change_eV'.split())
    w.writerows(rows)
def modes(K):
    eig=np.linalg.eigvalsh(K)
    assert min(eig)>0
    q=hbar*np.sqrt(eig*electron_volt*1e20/(start.get_masses()[-1]*atomic_mass))/electron_volt
    F=HarmonicThermo(q).get_helmholtz_energy(gas['T_K'],verbose=False)
    return dict(eigenvalues=eig.tolist(),quanta_eV=q.tolist(),wavenumber_cm1=(q*electron_volt/(2*np.pi*hbar*c*100)).tolist(),ZPE_eV=sum(q)*.5,Fvib_eV=F)
def summary(tag,h):
    g,K=derivatives(tag,h)
    x,e=data(tag)
    for key,shift in stencil(tag,x,h).items():
        assert np.allclose(data(key)[0],shift)
    info=dict(label=tag,shift_A=x.tolist(),step_A=h,energy_eV=e,delta_E_eV=e-base,
              hydrogen_force_eV_A=(-g).tolist(),norm_eV_A=float(np.linalg.norm(g)),
              Hessian_eV_A2=K.tolist(),**modes(K))
    return info
def finish(labels):
    from matplotlib import pyplot as plt
    rec=[summary(tag,h) for tag,h in labels]
    last=rec[-1]
    assert last['norm_eV_A']<.05,'H residual force too large'
    corr=last['Fvib_eV']-.5*gas['H2_G_minus_E_eV']
    dg=last['delta_E_eV']+corr
    results=dict(method='Frozen host, H-only harmonic estimate; not full surface free energy',
         T_K=gas['T_K'],pressure_Pa=gas['pressure_Pa'],bare_eV=ref['energy_eV'],gas_eV=gas['H2_eV'],
         gas_correction_eV=gas['H2_G_minus_E_eV'],steps=rec,correction_eV=corr,conditional_delta_G_eV=dg)
    (out/'H_only.json').write_text(json.dumps(results,indent=2))
    print('Final',last,'conditional dG',dg)
    fig,axes=plt.subplots(1,3,figsize=(12,4.4),layout='constrained')
    labs=[r['label'] for r in rec]
    axes[0].plot(['V6']+labs,[data('start')[1]-base]+[r['delta_E_eV'] for r in rec],'-o',color='#0d6a67')
    axes[0].set_title('Adsorption energy (eV)')
    axes[1].bar(labs,[r['norm_eV_A'] for r in rec],color='#23767b')
    axes[1].axhline(.05,ls='--',color='#ab522b',label='0.05 eV/Å')
    axes[1].legend(frameon=False)
    axes[1].set_title('Residual H force (eV/Å)')
    values=[last['delta_E_eV'],last['Fvib_eV'],-gas['H2_G_minus_E_eV']/2,dg]
    axes[2].bar(['ΔE','H vib.','−½ gas','ΔG*'],values,color=['#235677','#c87b3c','#c87b3c','#0d6a67'])
    axes[2].set_title('H-only estimate (eV)')
    axes[2].axhline(0,color='#888',lw=.6)
    for i,v in enumerate(values):
        axes[2].text(i,v+(.02 if v>0 else -.02),f'{v:+.3f}',ha='center',va='bottom' if v>0 else 'top')
    axes[2].margins(y=.18)
    for ax in axes:ax.spines[['top','right']].set_visible(False)
    fig.suptitle('C01   /   S5 vacancy    •    Frozen host    •    298.15 K, 1 bar',weight='bold')
    fig.savefig(out/'H_only.png',dpi=155)
if __name__=='__main__':
    finish([('A',.055),('B',.035),('C',.025)])
