"""Central differences independent of curvature used to propose each step."""
from rotopt import *
eps=.02
def point(key):
    return np.array(json.loads((folder/(key+'.json')).read_text())['offset'])
def probes(key,tag):
    x=step(key) if tag=='A' else point(key+'_'+tag)
    return [(key+'_'+tag+i+s,x+sign*eps*u) for i,u in zip('xyz',np.eye(3)) for s,sign in [('m',-1),('p',1)]]
def inspect(key,tag):
    center=key+'_'+tag
    e=energy(center)
    pm=np.array([[energy(center+i+s)-e for s in 'mp'] for i in 'xyz'])
    return np.diff(pm,axis=1).flatten()/(2*eps),pm.sum(1)/eps**2
def newpos(key,tag):
    g,diag=inspect(key,tag)
    A=K(key)
    A[np.diag_indices(3)]=diag
    w,v=np.linalg.eigh(A)
    delta=-v@((v.T@g)/np.maximum(w,1.5))
    return np.round(point(key+'_'+tag)+delta*min(1,.08/np.linalg.norm(delta)),7)
if __name__=='__main__':
    tag=sys.argv[1]
    chosen=sys.argv[2:] or keys
    if tag!='A':
        prev=chr(ord(tag)-1)
        batch([(key+'_'+tag,newpos(key,prev)) for key in chosen])
    batch([p for k in chosen for p in probes(k,tag)])
    for key in chosen:
        print(key,point(key+'_'+tag),energy(key+'_'+tag)-energy(key),inspect(key,tag))
