"""Joint five-coordinate relaxation using PySCF energy differences."""
from metal_joint import *
from itertools import combinations
axes='mwxyz'
eps=.02
I=np.eye(5)
def xy(q):
    r=json.loads((root/(q+'.json')).read_text())
    return np.array([r['mo'],r['w'],*r['shift']])
def args(i,x):
    return (i,*x[:2],i+1,*x[2:])
def cross(i,q):
    return {q+axes[a]+axes[b]:args(i,xy(q)+eps*(I[a]+I[b])) for a,b in combinations(range(5),2)}
def axial(i,q,x):
    d={q:args(i,x)}
    for a,k in enumerate(axes):
        for s,u in [('p',1),('m',-1)]:d[q+k+s]=args(i,x+u*eps*I[a])
    return d
def derivatives(q):
    pm=np.array([[energy(q+k+s)-energy(q) for s in 'mp'] for k in axes])
    return (pm[:,1]-pm[:,0])/(2*eps),pm.sum(1)/eps**2
def matrix(q):
    g,d=derivatives(q)
    K=np.diag(d)
    for a,b in combinations(range(5),2):
        u,v=axes[a],axes[b]
        K[a,b]=K[b,a]=(energy(q+u+v)-energy(q+u+'p')-energy(q+v+'p')+energy(q))/eps**2
    return K
def step(q,K):
    g,d=derivatives(q)
    w,v=np.linalg.eigh(K)
    dx=-v@((v.T@g)/np.maximum(w,1.0))
    return np.round(xy(q)+dx*min(1,.10/np.linalg.norm(dx)),8)
def combine(parts):
    return dict(x for pair in zip(*(d.items() for d in parts)) for x in pair)
if __name__=='__main__':
    batch(combine([cross(i,'j'+str(i)) for i in range(2)]))
    tasks=[]
    for i in range(2):
        q='j'+str(i)
        K=matrix(q)
        x=step(q,K)
        print(q,K,np.linalg.eigvalsh(K),x,flush=True)
        tasks.append(axial(i,'joint'+str(i)+'A',x))
    batch(combine(tasks))
    for i in range(2):
        q='joint'+str(i)+'A'
        print(q,energy(q)-energy('j'+str(i)),derivatives(q),flush=True)
