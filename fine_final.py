"""One level-3 step from the level-2 Mo state and full level-3 curvature at both sites."""
from fine_summary import *
def tasks3():
    x=suggest('check3Mo',coords('a0'),full('a0'))
    return points('check3new',0,x)|extra('check3new',0,x)|extra('check3W',1,coords('b1'))
if __name__=='__main__':
    dispatch(tasks3())
    for k in ['check3new','check3W']:
        print(k,E(k),np.linalg.norm(diff(k)[0]),np.linalg.eigvalsh(full(k)))
