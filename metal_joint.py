"""Evaluate a simultaneous H step and recheck forces on both metal coordinates."""
from metal_h import *
from rot_symmetric import centered
from metal_report import residual
def proposal(i):
    base=energy('q'+str(i))
    pm=np.array([[energy(f'h{i}{a}{s}')-base for s in 'mp'] for a in 'xyz'])
    g=(pm[:,1]-pm[:,0])/.04
    K=centered('C07_1','C') if i==0 else centered('C07_2','F')
    K[np.diag_indices(3)]=pm.sum(1)/.02**2
    w,v=np.linalg.eigh(K)
    d=-v@((v.T@g)/np.maximum(w,1.5))
    return np.round(d*min(1,.09/np.linalg.norm(d)),7)
def joint(i):
    x=np.r_[fit(i)[2],proposal(i)]
    d={}
    def args(y):return (i,*y[:2],1+i,*y[2:])
    d[f'j{i}']=args(x)
    for a,axis in zip('mwxyz',np.eye(5)):
        for sign,c in [(1,'p'),(-1,'m')]:
            d[f'j{i}{a}{c}']=args(x+sign*.02*axis)
    return d
def grad(i):
    return np.array([(energy(f'j{i}{a}p')-energy(f'j{i}{a}m'))/.04 for a in 'mwxyz'])
if __name__=='__main__':
    import time
    with ThreadPoolExecutor(5) as pool:
        futures=[]
        for i in [0,1]:
            for attempt in range(150):
                if all((root/f'h{i}{a}{s}.json').exists() for a in 'xyz' for s in 'pm'):break
                time.sleep(2)
            print(i,proposal(i),flush=True)
            futures.extend(pool.submit(job,p) for p in joint(i).items())
        for f in futures:f.result()
    for i in range(2):print(i,grad(i),energy(f'j{i}')-energy(f'q{i}'))
