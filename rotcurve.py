from rotforce import *
def mixed(key,tag):
    q=key+'_'+tag
    x=point(q)
    return [(q+i+j,x+eps*(np.eye(3)[a]+np.eye(3)[b])) for a,i in enumerate('xyz') for b,j in enumerate('xyz') if a<b]
def curvature(key,tag):
    q=key+'_'+tag
    A=np.diag(inspect(key,tag)[1])
    for a,i in enumerate('xyz'):
        for b,j in enumerate('xyz'):
            if a<b:
                A[a,b]=A[b,a]=(energy(q+i+j)-energy(q+i+'p')-energy(q+j+'p')+energy(q))/eps**2
    return A
def proposal(key,tag):
    if key=='C07_2' and tag=='D':return point(key+'_Dyp')
    g,diag=inspect(key,tag)
    w,v=np.linalg.eigh(curvature(key,tag))
    d=-v@((v.T@g)/np.maximum(w,.8))
    if key=='C03_1' and tag=='B':
        d=-g*.035/np.linalg.norm(g)
    return np.round(point(key+'_'+tag)+d*min(1,.085/np.linalg.norm(d)),7)
if __name__=='__main__':
    tag=sys.argv[1]
    chosen=sys.argv[2:] or keys
    if tag=='A':
        with ThreadPoolExecutor(2) as pool:list(pool.map(job,[p for key in chosen for p in mixed(key,tag)]))
    else:
        prev=chr(ord(tag)-1)
        batch([(key+'_'+tag,proposal(key,prev)) for key in chosen])
        batch([p for key in chosen for p in probes(key,tag)+mixed(key,tag)])
