import os,sys,json,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='4',MKL_NUM_THREADS='1')
root=Path('localH')
def run(k):
    key='fine_'+k
    if (root/(key+'.json')).exists():return
    log=root/(key+'.txt')
    with log.open('w') as f:
        subprocess.run([sys.executable,'-u','fine.py',k],stdout=f,stderr=subprocess.STDOUT,check=True)
    log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
if len(sys.argv)>1:
    from ase.io import read
    import gaussian as ga
    k=sys.argv[1]
    ga.level=2
    key='fine_'+k
    r=ga.calc(key,100,read(root/(k+'.cif')),guess=root/'center.npy')
    (root/(key+'.json')).write_text(json.dumps(r,indent=2))
else:
    with ThreadPoolExecutor(2) as pool:list(pool.map(run,['center','tow']))
