"""Level-2 endpoint forces for the same five degrees of freedom."""
from joint5 import *
labels=['joint0D','joint1B']
dest=Path('refined')
dest.mkdir(exist_ok=True)
def record(name):
    if name=='joint0D':return root/'fine_joint0D'
    return dest/name
def E(name):
    return json.loads(record(name).with_suffix('.json').read_text())['energy_eV']
def work(item):
    k,(i,x)=item
    if record(k).with_suffix('.json').exists():return
    log=dest/(k+'.txt')
    with log.open('w') as f:
        subprocess.run([sys.executable,'-u','fine5.py',k,str(i),*map(str,x)],stdout=f,stderr=subprocess.STDOUT,check=True)
    log.write_text('\n'.join(l for l in log.read_text().splitlines() if l.startswith(('cycle=','Extra cycle','nelec by numeric','converged SCF','RESULT')))+'\n')
    print(k,flush=True)
def points(k,i,x,size=.02):
    d={k:(i,x)}
    for a,u in zip(axes,I):
        for r,s in [('m',-1),('p',1)]:d[k+a+r]=(i,x+s*size*u)
    return d
def dispatch(d):
    with ThreadPoolExecutor(6) as pool:list(pool.map(work,d.items()))
def diff(k,size=.02):
    pm=np.array([[E(k+a+r)-E(k) for r in 'mp'] for a in axes])
    return (pm[:,1]-pm[:,0])/(2*size),pm.sum(1)/size**2
def initial():
    return combine([points(k,i,xy(k)) for i,k in enumerate(labels)])
if __name__=='__main__':
    if len(sys.argv)>1:
        import gaussian as ga
        ga.lib.num_threads(3)
        k=sys.argv[1];ga.level=3 if k.startswith("check3") else 2;i=int(sys.argv[2]);x=np.array(sys.argv[3:],float)
        a=state(i,*x)
        write(dest/(k+'.cif'),a)
        r=ga.calc(k,100,a,spin=1,guess=f'rotopt/C07_{i+1}_x.npy')
        r.update(offset=x.tolist(),side=i)
        (dest/(k+'.json')).write_text(json.dumps(r,indent=2))
    else:
        dispatch(initial())
        for k in labels:print(k,diff(k))
