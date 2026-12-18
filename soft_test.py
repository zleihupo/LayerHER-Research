"""Direct two-sided probes along the soft mode, independent of mixed differences."""
from joint_verify import *
q='joint0D'
def mode():
    w,v=np.linalg.eigh(matrix(q))
    u=v[:,0]
    return u if u[2]>=0 else -u
def tests():
    return {f'soft{a}{d}':args(0,xy(q)+sign*d*.01*mode()) for d in [2,4,8] for sign,a in [(1,'p'),(-1,'m')]}
if __name__=='__main__':
    print(mode(),flush=True)
    batch(tests())
    for d in [2,4,8]:
        p,m=[energy(f'soft{a}{d}')-energy(q) for a in 'pm']
        print(d,p,m,(p+m)/(.01*d)**2)
