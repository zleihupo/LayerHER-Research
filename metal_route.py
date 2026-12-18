"""Cross-check two sampled paths on a common nonuniform grid."""
from metal_fit import *
indices=[2,3,4,5,6,7,8,10,12,14]
def routes():
    a,b=fit(0)[2],fit(1)[2]
    d={}
    for i in indices:
        t=i/16
        seed=1 if i<=8 else 2
        if i%2:d['extra'+str(i)]=(t,0,0,seed)
        d['line'+str(i)]=(t,*((1-t)*a+t*b),seed)
    return d
if __name__=='__main__':batch(routes())
