"""Two-coordinate quadratic proposals. Direct DFT evaluation and central checks."""
from metal_scan import *
from scipy.optimize import minimize
def energy(name):
    if name in ('s0_11','s1_11'):
        name={'s0_11':'C07_1_C','s1_11':'C07_2_F'}[name]
        f=Path('rotopt')
    else:f=root
    return json.loads((f/(name+'.json')).read_text())['energy_eV']
def grid(t):
    return np.array([[energy(f's{t}_{i}{j}') for j in range(3)] for i in range(3)])
def fit(t):
    a=grid(t)
    g=np.array([a[2,1]-a[0,1],a[1,2]-a[1,0]])/(2*h)
    cross=(a[2,2]+a[0,0]-a[0,2]-a[2,0])/(4*h*h)
    K=np.array([[(a[2,1]+a[0,1]-2*a[1,1])/h**2,cross],[cross,(a[1,2]+a[1,0]-2*a[1,1])/h**2]])
    def q(x):return x@g+.5*x@K@x
    result=minimize(q,np.zeros(2),bounds=[(-.20,.20)]*2,method='L-BFGS-B')
    assert result.success
    return g,K,result.x.round(7),result.fun
def follow():
    d={}
    for t in [0,1]:
        x=fit(t)[2]
        for suffix,dx in zip(['','mp','mm','wp','wm'],[[0,0],[.02,0],[-.02,0],[0,.02],[0,-.02]]):
            d[f'q{t}'+suffix]=(t,*(x+dx),1+t)
    return d
if __name__=='__main__':
    for t in [0,1]:print(t,fit(t),flush=True)
    batch(follow())

