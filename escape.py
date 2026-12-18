from soft_report import *
def trial():
    a,b,c=[energy(f'softp{i}') for i in (4,8,12)]
    assert a>b<c
    t=.08+.02*(a-c)/(a-2*b+c)
    return np.round(xy(q)+mode()*t,8)
def inspect5(s):
    g,d=derivatives(s)
    K=matrix(s)
    print(s,energy(s)-energy(q),g,np.linalg.norm(g),np.linalg.eigvalsh(K),flush=True)
    return np.linalg.norm(g)<.05 and np.linalg.eigvalsh(K)[0]>0
if __name__=='__main__':
    pos=trial()
    for s in ['escapeA','escapeB','escapeC']:
        pts=axial(0,s,pos)
        for i,j in combinations(range(5),2):
            pts[s+axes[i]+axes[j]]=args(0,pos+eps*(I[i]+I[j]))
        batch(pts)
        if inspect5(s):break
        pos=step(s,matrix(s))
