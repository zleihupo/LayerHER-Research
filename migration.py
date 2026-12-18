"""Build a portable viewer from the archived path and the current force audit."""
from pathlib import Path
from ase.io import read
import numpy as np,json,csv
out=Path('results')
images=read(out/'neb_connection.extxyz',':')
rows=list(csv.DictReader((out/'neb_connection.csv').open()))
audit=out/'path_forces.csv'
checks={r['key']:r for r in csv.DictReader(audit.open())} if audit.exists() else {}
assert len(rows)==len(images)==15
center=(images[0].positions[-1]+images[-1].positions[-1])/2
center[2]=images[0].positions[0,2]
atoms=[]
for i in range(-2,3):
 for j in range(-2,3):
    for k,s in enumerate(images[0].get_chemical_symbols()):
        if s=='H':continue
        v=images[0].positions[k]+images[0].cell[0]*i+images[0].cell[1]*j-center
        if np.linalg.norm(v[:2])<5.8:atoms.append([s,k,*v.tolist()])
links=[]
for i,a in enumerate(atoms):
 for j,b in enumerate(atoms[:i]):
    if (a[0] in ['Mo','W'])!=(b[0] in ['Mo','W']) and np.linalg.norm(np.subtract(a[2:],b[2:]))<2.85:links.append([i,j])
frames=[]
for n,(a,r) in enumerate(zip(images,rows)):
    actual=read('refined/'+r['key']+'.cif')
    assert np.allclose(a.positions,actual.positions,atol=1e-7)
    h=a.positions[-1]-center
    q=checks.get(r['key'])
    frames.append(dict(h=h.tolist(),dz=(a.positions[:,2]-images[0].positions[:,2]).tolist(),energy=float(r['from_Mo_eV']),s=float(r['length_A']),force=float(q['criterion']) if q else None,mo=a.get_distance(-1,5,mic=True),w=a.get_distance(-1,3,mic=True)))
payload=json.dumps(dict(atoms=atoms,links=links,frames=frames),separators=(',',':'))
(out/'migration.html').write_text(Path('migration_template.html').read_text(encoding='utf8').replace('/*DATA*/',payload),encoding='utf8')
