"""Matched upper S vacancy electronic-energy screen on the original generated cells."""
import os,sys,subprocess,json,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='3',MKL_NUM_THREADS='1')
root=Path('screen')
root.mkdir(exist_ok=True)
def site(src):
    return next(i for i in [4,1,7,10] if src[i].symbol=='S' and src[i].z>src[0].z)
def build(code,ads):
    from ase.io import read
    from ase import Atom
    src=read('results/'+code+'.cif')
    i=site(src)
    ref=read('results/C01.cif')
    h=read('relax/C.cif')[-1].position.copy()
    h[:2]+=src[i].position[:2]-ref[4].position[:2]
    h[2]+=src[0].z-ref[0].z
    del src[i]
    src.info.pop('occupancy',None)
    if ads:src.append(Atom('H',h))
    return src
def job(key):
    if (root/(key+'.json')).exists():return
    log=root/(key+'.txt')
    with log.open('w') as f:
        p=subprocess.run([sys.executable,'-u','screen.py','single',key],stdout=f,stderr=subprocess.STDOUT)
    if p.returncode:
        print('failed',key,flush=True)
        return
    log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(key,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='single':
        from ase.io import write
        import gaussian as ga
        ga.level=1
        ga.lib.num_threads(3)
        key=sys.argv[2]
        code,kind=key.split('_')
        ads=kind=='H'
        a=build(code,ads)
        write(root/(key+'.cif'),a)
        warm=16 if ads else 24
        r=ga.calc(key,100,a,warm,spin=1 if ads else 2)
        r['warm']=warm
        r['parent']=hashlib.sha256(Path('results/'+code+'.cif').read_bytes()).hexdigest()
        (root/(key+'.json')).write_text(json.dumps(r,indent=2))
    else:
        with ThreadPoolExecutor(6) as pool:list(pool.map(job,[code+'_'+kind for code in sys.argv[1:] for kind in ['bare','H']]))

