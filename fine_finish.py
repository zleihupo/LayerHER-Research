"""Complete level 2 endpoint checks, including a new Hessian at each accepted trial."""
from fine_opt import *
def coords(k):
    return np.array(json.loads(record(k).with_suffix('.json').read_text())['offset'])
def advance(key,i):
    k=labels[i]
    x=coords(key)
    B=full(k)
    s=x-xy(k)
    y=diff(key)[0]-diff(k)[0]
    z=B@s
    if y@s>1e-8:B+=np.outer(y,y)/(y@s)-np.outer(z,z)/(s@z)
    B[np.diag_indices(5)]=diff(key)[1]
    return suggest(key,x,B)
def next_batch():
    return points('b1',1,advance('a1',1))|extra('a0',0,coords('a0'))
def run():
    dispatch(next_batch())
    print('Mo',np.linalg.eigvalsh(full('a0')),flush=True)
    print('W',E('b1')-E('a1'),np.linalg.norm(diff('b1')[0]),flush=True)
    dispatch(extra('b1',1,coords('b1')))
    print('W eigen',np.linalg.eigvalsh(full('b1')),flush=True)
if __name__=='__main__':run()
