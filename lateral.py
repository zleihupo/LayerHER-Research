"""Fixed-host local H displacements. Units of displacement are 0.01 angstrom."""
import os,sys,json,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='3',MKL_NUM_THREADS='1')
root=Path('localH')
root.mkdir(exist_ok=True)
guess=root/'center.npy'
def run(k):
    if (root/(k+'.json')).exists() and (k!='center' or guess.exists()):return
    log=root/(k+'.txt')
    with log.open('w') as f:
        subprocess.run([sys.executable,'-u','lateral.py','single',k],stdout=f,stderr=subprocess.STDOUT,check=True)
    log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(k,flush=True)
points=dict(center=(0,0,0),xp=(8,0,0),xm=(-8,0,0),yp=(0,8,0),ym=(0,-8,0),zp=(0,0,6),zm=(0,0,-6),pp=(0,8,6),mm=(0,-8,-6))
points=dict(center=(0,0,0),bridge=(0,-60,0),side=(0,-30,0),mo=(0,50,0),tow=(43,-25,0))
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='single':
        import gaussian as ga
        import numpy as np
        from ase.io import read,write
        ga.level=1
        ga.lib.num_threads(3)
        k=sys.argv[2]
        a=read('vacancy/1-5-135.cif')
        a[-1].z=a[0].z+1.21
        a.positions[-1]+=np.array(points[k])/100
        write(root/(k+'.cif'),a)
        r=ga.calc(k,100,a,16,guess=None if k=='center' else guess,save_dm=guess if k=='center' else None)
        r['offset']=points[k]
        (root/(k+'.json')).write_text(json.dumps(r,indent=2))
    else:
        run('center')
        with ThreadPoolExecutor(4) as pool:list(pool.map(run,list(points)[1:]))

