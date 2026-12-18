"""Refit all mixed terms on the new grid. Never take grid-1 force as a label."""
from fine5 import *
def extra(k,i,x):
    return {k+axes[a]+axes[b]:(i,x+eps*(I[a]+I[b])) for a,b in combinations(range(5),2)}
def full(k):
    g,d=diff(k)
    K=np.diag(d)
    for a,b in combinations(range(5),2):
        u,v=axes[a],axes[b]
        K[a,b]=K[b,a]=(E(k+u+v)-E(k+u+'p')-E(k+v+'p')+E(k))/eps**2
    return K
def suggest(k,x,K):
    w,V=np.linalg.eigh(K)
    dx=-V@((V.T@diff(k)[0])/np.maximum(w,1.25))
    return np.round(x+dx*min(1,.07/max(np.linalg.norm(dx),1e-12)),8)
def initial_mixed():
    return combine([extra(k,i,xy(k)) for i,k in enumerate(labels)])
def propose():
    jobs={}
    for i,k in enumerate(labels):
        K=full(k)
        g=diff(k)[0]
        x=suggest(k,xy(k),K)
        print(k,np.linalg.norm(g),np.linalg.eigvalsh(K),x-xy(k),flush=True)
        if np.linalg.norm(g)>=.05 or np.linalg.eigvalsh(K)[0]<=0:
            jobs.update(points(f'a{i}',i,x))
    return jobs
if __name__=='__main__':
    dispatch(initial_mixed())
    dispatch(propose())
    for i in range(2):
        k=f'a{i}'
        if (dest/(k+'.json')).exists():print(k,E(k)-E(labels[i]),diff(k),flush=True)
