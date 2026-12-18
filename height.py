import os,sys
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='3',MKL_NUM_THREADS='1')
import subprocess,json,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path('height')
root.mkdir(exist_ok=True)
def job(key):
    dest=root/(key+'.json')
    if dest.exists():return
    with (root/(key+'.txt')).open('w') as log:
        p=subprocess.run([sys.executable,'-u','height.py','single',key],stdout=log,stderr=subprocess.STDOUT)
    raw=root/(key+'.txt')
    lines=raw.read_text(errors='replace').splitlines()
    if p.returncode:raise RuntimeError('Check '+str(raw))
    raw.write_text('\n'.join(s for s in lines if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(key,p.returncode,flush=True)
if sys.argv[1]=='single':
    import gaussian as ga
    from ase.io import read,write
    ga.lib.num_threads(3)
    key=sys.argv[2]
    grid,site,h=map(int,key.split('-'))
    ga.level=grid
    name='C01_S'+str(site)
    path=Path('adsorption')/(name+'.cif')
    atoms=read(path)
    assert atoms[site-1].symbol=='S' and atoms[-1].symbol=='H'
    assert abs(atoms[-1].z-atoms[site-1].z-1.4)<1e-6
    atoms[-1].z=atoms[site-1].z+h/100
    write(root/(key+'.cif'),atoms)
    result=ga.calc(name,100,atoms,16)
    result.update(height_A=h/100,input_hash=hashlib.sha256(path.read_bytes()).hexdigest())
    (root/(key+'.json')).write_text(json.dumps(result,indent=2))
else:
    if sys.argv[1]=='all':sys.argv[1:]=[f'{g}-{s}-{h}' for g in (0,1) for s in (2,5,8,11) for h in ((130,139,140,150) if s in (2,5) else (140,)) if (s,h)!=(2,140)]
    with ThreadPoolExecutor(5) as pool:list(pool.map(job,sys.argv[1:]))

