"""Refine a stable quadratic stencil; verify the force by new DFT evaluations."""
from stencil import *
def center_next():
    x,_=data('A')
    g,K=derivatives('A')
    if np.min(np.linalg.eigvalsh(K))<=0:raise ValueError('No stable quadratic model')
    delta=-np.linalg.solve(K,g)
    if np.linalg.norm(delta)>.14:raise ValueError('Step outside local fit')
    return np.round(x+delta,6)
def verify(tag,h):
    x,e=data(tag)
    g=np.array([(data(tag+k+'p')[1]-data(tag+k+'m')[1])/(2*h) for k in 'xyz'])
    diag=np.array([(data(tag+k+'p')[1]+data(tag+k+'m')[1]-2*e)/h**2 for k in 'xyz'])
    print(tag,x,e,'derivatives',g,'norm',np.linalg.norm(g),'diagonal',diag,flush=True)
    return g,diag
if __name__=='__main__':
    pos=center_next()
    print('Trial',pos,flush=True)
    batch(stencil('B',pos,.035,True))
    verify('B',.035)

