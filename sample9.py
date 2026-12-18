"""Local energy samples relative to V8 frozen adsorption geometries."""
import os,sys,json,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='3',MKL_NUM_THREADS='1')
import numpy as np
root=Path('opt')
root.mkdir(exist_ok=True)
def job(item):
    key,pos=item
    dest=root/(key+'.json')
    if dest.exists():
        assert np.allclose(json.loads(dest.read_text())['offset_A'],pos)
        return
    log=root/(key+'.txt')
    with log.open('w') as f:
        rc=subprocess.run([sys.executable,'-u','sample9.py','single',key,*map(str,pos)],stdout=f,stderr=subprocess.STDOUT).returncode
    raw=log.read_text(errors='replace')
    log.write_text('\n'.join(x for x in raw.splitlines() if x.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT','RuntimeError')))+'\n')
    print(key,rc,flush=True)
def batch(d):
    with ThreadPoolExecutor(7) as workers:list(workers.map(job,d.items()))
def initial():
    return {c+'_'+k:v for c in ['C03','C07'] for k,v in dict(xy=[.08,-.08,0],xz=[.08,0,-.08],yz=[0,-.08,-.08]).items()}
if __name__=='__main__':
    if sys.argv[1]=='single':
        from ase.io import read,write
        import gaussian as ga
        ga.lib.num_threads(3)
        ga.level=1
        key=sys.argv[2]
        pos=np.array(sys.argv[3:],float)
        code=key[:3]
        a=read('screen/'+code+'_H.cif')
        a.positions[-1]+=pos
        write(root/(key+'.cif'),a)
        dm=root/(code+'_xy.npy')
        seed=dm if key not in initial() and dm.exists() else None
        r=ga.calc(key,100,a,36,guess=seed,save_dm=root/(key+'.npy') if key in initial() else None)
        r.update(offset_A=pos.tolist(),seed=seed.name if seed else 'atom')
        (root/(key+'.json')).write_text(json.dumps(r,indent=2))
    else:batch(initial())

