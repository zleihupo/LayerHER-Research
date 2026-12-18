"""Quasi-Newton hydrogen-only updates with three one-sided samples per start."""
from directions import geometry
from optimize9 import hessian
import numpy as np,sys,json,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
folder=Path('rotopt')
folder.mkdir(exist_ok=True)
keys=['C07_1','C07_2','C03_1','C03_2']
h=.025
def evaluate(name,offset):
    import gaussian as ga
    ga.level=1
    ga.lib.num_threads(3)
    c,k,stage=name.split('_')
    a=geometry(c,int(k))
    a.positions[-1]+=offset
    dm=folder/(c+'_'+k+'_x.npy')
    seed=dm if stage not in ['x','y','z'] and dm.exists() else Path('opt')/(c+'_xy.npy')
    r=ga.calc(name,100,a,spin=1,guess=seed,save_dm=dm if stage=='x' else None)
    r.update(offset=offset.tolist(),seed=str(seed.as_posix()))
    (folder/(name+'.json')).write_text(json.dumps(r,indent=2))
def job(pair):
    name,x=pair
    f=folder/(name+'.json')
    if f.exists():
        assert np.allclose(json.loads(f.read_text())['offset'],x)
        return
    log=folder/(name+'.txt')
    with log.open('w') as fp:
        p=subprocess.run([sys.executable,'-u','rotopt.py','one',name,*map(str,x)],stdout=fp,stderr=subprocess.STDOUT)
    if p.returncode==0:
        log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(name,p.returncode,flush=True)
def batch(pairs):
    with ThreadPoolExecutor(6) as pool:list(pool.map(job,pairs))
def energy(key):
    base=Path('directions') if key in keys else folder
    return json.loads((base/(key+'.json')).read_text())['energy_eV']
def K(key):
    c,k=key.split('_')
    t=int(k)*np.pi*2/3
    u,v=np.cos(t),np.sin(t)
    Q=np.array([[u,-v,0],[v,u,0],[0,0,1]])
    return Q@hessian(c+'_B',.025)@Q.T
def step(key):
    A=K(key)
    g=np.array([(energy(key+'_'+i)-energy(key))/h for i in 'xyz'])-np.diag(A)*h/2
    d=-np.linalg.solve(A,g)
    return np.round(d*min(1,.14/np.linalg.norm(d)),7)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='one':evaluate(sys.argv[2],np.array(sys.argv[3:],float))
    else:
        batch([(key+'_'+i,x) for i,x in zip('xyz',h*np.eye(3)) for key in keys])
        batch([(key+'_A',step(key)) for key in keys if all((folder/(key+'_'+i+'.json')).exists() for i in 'xyz')])
