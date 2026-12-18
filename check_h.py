from newton_h import *
def step(tag,h):
    x,e=data(tag)
    g,K=derivatives(tag,h)
    print(tag,'gradient',g,'norm',np.linalg.norm(g),'curvatures',np.linalg.eigvalsh(K),flush=True)
    if np.min(np.linalg.eigvalsh(K))<=0:raise ValueError('Unstable curvature')
    delta=-np.linalg.solve(K,g)
    assert np.linalg.norm(delta)<.15
    return np.round(x+delta,6)
if __name__=='__main__':
    pos=step('B',.035)
    print('Next',pos,flush=True)
    batch(stencil('C',pos,.025,True))
    verify('C',.025)

