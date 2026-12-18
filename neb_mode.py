"""Two-sided downhill check with direct energies and direction alignment."""
from neb_stationary import *
def stages():
    x=peak()
    for k in ['check3TA','check3TB','check3TC']:
        yield k,x
        if info(k):return
        x=move(k,x)
def downhill(k,x):
    w,v=np.linalg.eigh(full(k));u=v[:,0]
    if u@(end-start)<0:u=-u
    d={f'check3N{a}{s}':task(x+sign*.01*s*u,0) for a,sign in [('p',1),('m',-1)] for s in [4,8,12]}
    return d,u
if __name__=='__main__':
    k,x=list(stages())[-1]
    if info(k):
        d,u=downhill(k,x)
        print('alignment',u@(end-start)/np.linalg.norm(end-start),flush=True)
        dispatch(d)
        for name in d:print(name,E(name)-E(k))
