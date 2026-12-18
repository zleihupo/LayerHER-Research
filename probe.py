"""Matched upper S vacancy electronic-energy screen on the original generated cells."""
import os,sys,subprocess,json,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='3',MKL_NUM_THREADS='1')
root=Path('probe')
root.mkdir(exist_ok=True)
from screen import build
def job(key):
    if (root/(key+'.json')).exists():return
    log=root/(key+'.txt')
    with log.open('w') as f:
        p=subprocess.run([sys.executable,'-u','probe.py','single',key],stdout=f,stderr=subprocess.STDOUT)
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
        ads=True
        a=build(code,ads)
        delta=.08 if kind[-1]=='p' else -.08
        a.positions[-1,'xyz'.index(kind[0])]+=delta
        write(root/(key+'.cif'),a)
        retry=os.environ.get('RETRY_SCF')=='1'
        warm=80 if retry else 36
        r=ga.calc(key,100,a,warm,spin=1,pre_shift=.075 if retry else .25)
        r['warm']=warm
        r['pre_shift']=.075 if retry else .25
        r['parent']=hashlib.sha256(Path('results/'+code+'.cif').read_bytes()).hexdigest()
        (root/(key+'.json')).write_text(json.dumps(r,indent=2))
    else:
        with ThreadPoolExecutor(5) as pool:list(pool.map(job,[code+'_'+kind for code in sys.argv[1:] for kind in ['xp','xm','zp','zm','yp','ym']]))


