"""Rotate the SAME displacement around a fixed vacancy. Never change host coordinates."""
from pathlib import Path
import json,sys,subprocess
from concurrent.futures import ThreadPoolExecutor
from screen import build,site
from ase.io import read,write
import numpy as np
root=Path('directions')
def geometry(code,k):
    a=build(code,True)
    p=read(f'results/{code}.cif')
    r=p[site(p)].position
    v=a[-1].position-r
    theta=k*2*np.pi/3
    x,y=v[:2]
    c,s=np.cos(theta),np.sin(theta)
    a[-1].position=r+[c*x-s*y,s*x+c*y,v[2]]
    return a
def run(key):
    code,k=key.split('_')
    import gaussian as ga
    ga.level=1
    ga.lib.num_threads(3)
    a=geometry(code,int(k))
    write(root/(key+'.cif'),a)
    res=ga.calc(key,100,a,16,spin=1)
    (root/(key+'.json')).write_text(json.dumps(res,indent=2))
def job(key):
    if (root/(key+'.json')).exists():return
    log=root/(key+'.txt')
    with log.open('w') as f:
        subprocess.run([sys.executable,'-u','directions.py',key],stdout=f,stderr=subprocess.STDOUT,check=True)
    log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
if __name__=='__main__':
    root.mkdir(exist_ok=True)
    if len(sys.argv)>1:run(sys.argv[1])
    else:
        with ThreadPoolExecutor(4) as pool:list(pool.map(job,[f'{c}_{k}' for c in ['C03','C07'] for k in [1,2]]))
