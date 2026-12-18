"""Independent level-3 central forces for all five components at level-2 candidates."""
from fine_finish import *
def samples():
    return combine([points('check3Mo',0,coords('a0')),points('check3W',1,advance('a1',1))])
if __name__=='__main__':
    items=list(samples().items())
    with ThreadPoolExecutor(2) as pool:list(pool.map(work,items[:8]))
    dispatch(dict(items[8:]))
    for k in ['check3Mo','check3W']:print(k,E(k),diff(k)[0],np.linalg.norm(diff(k)[0]))
