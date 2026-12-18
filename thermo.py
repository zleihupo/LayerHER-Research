"""Fixed-host harmonic estimate in eV. No replacement of negative eigenvalues."""
import json,csv
from pathlib import Path
import numpy as np
from scipy.constants import hbar,electron_volt,atomic_mass,c
from ase.io import read,write
from ase.thermochemistry import IdealGasThermo,HarmonicThermo
from local_h import points
from verify_inputs import digest
assert digest()==Path('gdf/inputs.sha256').read_text()
T=298.15
P=100000
m=read('adsorption/H2.cif')
m.pbc=False
mass=m.get_masses()[0]
def quantum(k,mass):
    assert np.all(np.asarray(k)>0)
    return hbar*np.sqrt(k*electron_volt*1e20/(mass*atomic_mass))/electron_volt
def E(f):
    r=json.loads(Path(f).read_text())
    assert r['grid_level']==1 and r['cutoff_Ha']==100
    return r['energy_eV']
gas=np.array([(d/100,E(f'gas/{d}.json')) for d in range(68,85,2)])
assert abs(gas[3,1]-E('gdf/1/H2.json'))<1e-6
poly=np.polynomial.Polynomial.fit(*gas[:5].T,3)
r,=[v for v in poly.deriv().roots() if .70<v<.74]
q=quantum(poly.deriv(2)(r),mass/2)
m.set_distance(0,1,r,fix=.5)
gas_corr=IdealGasThermo([q],geometry='linear',atoms=m,symmetrynumber=2,spin=0).get_gibbs_energy(T,P,verbose=False)
print('H2',r,q,gas_corr,poly(r))
bare=E('triplet/1-5-0.json')
ref=bare+poly(r)/2
host=read('triplet/1-5-0.cif')
a=read('localH/center.cif')
assert np.allclose(host.positions,a.positions[:-1]) and np.array_equal(host.numbers,a.numbers[:-1])
assert abs(a[-1].z-host[0].z-1.21)<1e-6
e={}
for k,offset in points.items():
    f=Path('localH')/k
    b=read(f.with_suffix('.cif'))
    assert np.allclose(a.positions[:-1],b.positions[:-1]) and np.allclose(a.cell,b.cell)
    assert np.allclose(b.positions[-1]-a.positions[-1],np.array(offset)/100)
    e[k]=E(f.with_suffix('.json'))
ep=np.array([e[k+'p'] for k in 'xyz'])
em=np.array([e[k+'m'] for k in 'xyz'])
h=np.array([.08,.08,.06])
grad=(ep-em)/(2*h)
K=np.diag((ep+em-2*e['center'])/h**2)
# Mirror through the vertical Mo-H plane forbids xz and xy terms.
K[1,2]=K[2,1]=(e['pp']+e['mm']-2*e['center']-K[1,1]*h[1]**2-K[2,2]*h[2]**2)/(2*h[1]*h[2])
vals=np.linalg.eigvalsh(K)
print('gradient',grad,'Hessian',K,'eigenvalues',vals)
# A nonstationary point cannot define an equilibrium harmonic adsorbate.
from lateral import points as extra
out=Path('results')
rows=[]
def checked(k,z,dx,dy,file):
    b=read(file.with_suffix('.cif'))
    assert np.array_equal(b.numbers,a.numbers) and np.allclose(b.cell,a.cell)
    assert np.allclose(b.positions[:-1],host.positions)
    assert np.allclose(b.positions[-1]-a.positions[-1],[dx,dy,z-1.21])
    en=E(file.with_suffix('.json'))
    log=file.with_suffix('.txt').read_text().splitlines()
    assert 'converged SCF energy' in log[-2] and abs(float(log[-1].split()[-1])-en)<1e-7
    rows.append([k,z,dx,dy,en,en-ref,en-e['center']])
for d in (95,105,115,125,135,145):
    checked('z'+str(d),d/100,0,0,Path('vacancy')/f'1-5-{d}')
for k,(x,y,z) in {**points,**extra}.items():
    checked(k,(121+z)/100,x/100,y/100,Path('localH')/k)
with open(out/'S5_positions.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow('label height_A dx_A dy_A total_eV delta_E_eV vs_center_eV'.split())
    w.writerows(rows)
with open(out/'gas_scan.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['bond_A','H2_eV'])
    w.writerows(gas)
report=dict(T_K=T,pressure_Pa=P,H2_bond_A=r,H2_eV=poly(r),vib_quantum_eV=q,
            H2_wavenumber_cm1=q*electron_volt/(2*np.pi*hbar*c*100),
            H2_ZPE_eV=q/2,H2_G_minus_E_eV=gas_corr,
            center_gradient_eV_A=grad.tolist(),curvature_eV_A2=K.tolist(),
            eigenvalues_eV_A2=vals.tolist(),delta_G_H_eV=None,
            reason='Nonstationary center; negative lateral curvatures. No stable adsorbate frequencies.')
(out/'thermal_check.json').write_text(json.dumps(report,indent=2))
print('lowest sampled',min(rows,key=lambda row:row[4]))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axes=plt.subplots(1,2,figsize=(10,4.4),layout='constrained')
ax,bx=axes
scan=sorted((z,de) for k,z,x,y,_,de,_ in rows if x==y==0 and k not in ('zm',))
ax.plot(*zip(*scan),'-o',color='#156768')
ax.axhline(0,color='#8898a4',lw=.8)
ax.set(xlabel='Height above metal plane (Å)',ylabel='Adsorption energy (eV)',title='Above vacancy center')
samples=sorted((val*1000,k) for k,z,x,y,_,de,val in rows if z==1.21 and k!='center')
bx.barh([k for val,k in samples],[val for val,k in samples],color=['#187472' if val<0 else '#b05537' for val,k in samples])
bx.axvline(0,color='#333',lw=.7)
bx.set(xlabel='Energy vs center (meV)',title='Lateral shifts at 1.21 Å')
fig.suptitle('C01   /   S5 vacancy, fixed host, Becke 1',weight='bold')
fig.savefig(out/'S5_positions.png',dpi=160)
fine=[]
for k in ['center','tow']:
    rec=json.loads(Path(f'localH/fine_{k}.json').read_text())
    assert rec['grid_level']==2 and rec['spin']==1 and rec['name']=='fine_'+k
    assert Path(f'localH/fine_{k}.txt').read_text().splitlines()[-1].startswith('RESULT fine_'+k)
    fine.append(rec['energy_eV'])
with open(out/'grid_check.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['Becke','center_eV','tow_eV','difference_eV'])
    w.writerow([1,e['center'],E('localH/tow.json'),E('localH/tow.json')-e['center']])
    w.writerow([2,*fine,fine[1]-fine[0]])
print('grid 2 offset',fine[1]-fine[0])
