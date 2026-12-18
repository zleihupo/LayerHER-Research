"""Matched vertical displacements of both metals, plus a frozen straight-line probe."""
from directions import geometry
from pathlib import Path
from ase.io import read,write
import numpy as np,json,sys,subprocess
from concurrent.futures import ThreadPoolExecutor
root=Path('metal_scan')
root.mkdir(exist_ok=True)
h=.06
def state(t,mo,w,dx=0.,dy=0.,dz=0.):
    a,b=[read(f'results/C07_{i}_updated.cif') for i in [1,2]]
    assert np.allclose(a.positions[:-1],b.positions[:-1])
    assert a[5].symbol=='Mo' and a[3].symbol=='W'
    assert np.argmin(a.get_distances(-1,range(11),mic=True))==5
    assert np.argmin(b.get_distances(-1,range(11),mic=True))==3
    assert np.linalg.norm(a.positions[-1]-b.positions[-1])<1.10
    a.positions[-1]+=t*(b.positions[-1]-a.positions[-1])
    a.positions[-1]+=[dx,dy,dz]
    a.positions[5,2]+=mo
    a.positions[3,2]+=w
    return a
def tasks():
    d={}
    for i,j in [(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,1),(1,-1),(-1,-1)]:
        for t in [0,1]:d[f's{t}_{i+1}{j+1}']=(t,h*i,h*j,1+t)
    for n in [1,2,3,4,5,6,7]:
        d[f'p{n}']=(n/8,0,0,1 if n<=4 else 2)
    d['mid2']=(.5,0,0,2)
    return d
def worker(name,t,mo,w,seed,*shift):
    import gaussian as ga
    ga.level=1
    ga.lib.num_threads(3)
    a=state(t,mo,w,*shift)
    write(root/(name+'.cif'),a)
    r=ga.calc(name,100,a,spin=1,guess=f'rotopt/C07_{seed}_x.npy')
    r.update(t=t,mo=mo,w=w,seed=seed,shift=list(shift))
    (root/(name+'.json')).write_text(json.dumps(r,indent=2))
def job(pair):
    name,args=pair
    dest=root/(name+'.json')
    if dest.exists():
        rec=json.loads(dest.read_text())
        assert np.allclose([rec[s] for s in ('t','mo','w','seed')]+rec.get('shift',[]),args)
        return
    log=root/(name+'.txt')
    with log.open('w') as f:
        r=subprocess.run([sys.executable,'-u','metal_scan.py',name,*map(str,args)],stdout=f,stderr=subprocess.STDOUT)
    if not r.returncode:
        log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(name,r.returncode,flush=True)
def batch(d):
    with ThreadPoolExecutor(6) as pool:list(pool.map(job,d.items()))
if __name__=='__main__':
    if len(sys.argv)>1:worker(sys.argv[1],*map(float,sys.argv[2:5]),int(sys.argv[5]),*map(float,sys.argv[6:]))
    else:batch(tasks())
