from rotcurve import *
def reverse(key,tag):
    c=point(key+'_'+tag)
    return [(name+'n',2*c-x) for name,x in mixed(key,tag)]
def centered(key,tag):
    A=curvature(key,tag)
    q=key+'_'+tag
    for a,i in enumerate('xyz'):
        for b,j in enumerate('xyz'):
            if a<b:
                value=(energy(q+i+j+'n')-energy(q+i+'m')-energy(q+j+'m')+energy(q))/eps**2
                A[a,b]=A[b,a]=(A[a,b]+value)/2
    return A
if __name__=='__main__':
    pairs=[p for q in sys.argv[1:] for p in reverse(q[:-2],q[-1])]
    with ThreadPoolExecutor(3) as pool:list(pool.map(job,pairs))
