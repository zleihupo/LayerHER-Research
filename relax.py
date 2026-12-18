"""Parallel finite differences for one adsorbed H. Coordinates in angstrom."""
import os,sys,json,subprocess
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='3',MKL_NUM_THREADS='1')
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
root=Path('relax')
root.mkdir(exist_ok=True)
def job(item):
    name,offset=item
    dest=root/(name+'.json')
    if dest.exists():
        assert np.allclose(json.loads(dest.read_text())['shift'],offset)
        return
    log=root/(name+'.txt')
    with log.open('w') as f:
        p=subprocess.run([sys.executable,'-u','relax.py','single',name,*map(str,offset)],stdout=f,stderr=subprocess.STDOUT)
    if p.returncode:print('failed',name,flush=True);return
    log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(name,json.loads(dest.read_text())['energy_eV'],flush=True)
def batch(items):
    with ThreadPoolExecutor(7) as pool:list(pool.map(job,items.items()))
if __name__=='__main__':
    if sys.argv[1]=='single':
        import gaussian as ga
        from ase.io import read,write
        ga.level=1
        ga.lib.num_threads(3)
        name=sys.argv[2]
        shift=np.array(sys.argv[3:],float)
        a=read('localH/tow.cif')
        a.positions[-1]+=shift
        write(root/(name+'.cif'),a)
        r=ga.calc(name,100,a,16,guess=Path('localH/center.npy'))
        r['shift']=shift.tolist()
        (root/(name+'.json')).write_text(json.dumps(r,indent=2))
    elif sys.argv[1]=='first':
        batch({axis+s:np.eye(3)[i]*v for i,axis in enumerate('xyz') for s,v in [('p',.10),('m',-.10)]})


