"""Pristine frozen parents for matched neutral vacancy energies."""
import sys,os,json,hashlib,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='3')
root=Path('parents')
root.mkdir(exist_ok=True)
def job(code):
    if (root/(code+'.json')).exists():return
    path=root/(code+'.txt')
    with path.open('w') as f:
        p=subprocess.run([sys.executable,'-u','parent_energy.py','single',code],stdout=f,stderr=subprocess.STDOUT)
    if p.returncode:print('failed',code,flush=True);return
    path.write_text('\n'.join(l for l in path.read_text().splitlines() if l.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(code,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='single':
        import gaussian as ga
        from ase.io import read
        code=sys.argv[2]
        path=Path('results')/(code+'.cif')
        a=read(path)
        assert len(a)==12
        ga.lib.num_threads(3)
        ga.level=1
        rec=ga.calc(code,100,a,40,spin=0)
        rec['sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
        (root/(code+'.json')).write_text(json.dumps(rec,indent=2))
    else:
        with ThreadPoolExecutor(5) as pool:list(pool.map(job,sys.argv[1:]))
