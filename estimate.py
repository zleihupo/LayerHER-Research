from fit import *
from scipy.interpolate import RBFInterpolator
from scipy.optimize import minimize
def estimate(keys):
    x,y=map(np.array,zip(*[data(n) for n in keys]))
    y-=data('start')[1]
    f=RBFInterpolator(x,y,kernel='cubic',degree=2,smoothing=.0002)
    i=np.argmin(y)
    sol=minimize(lambda p:f(p[None,:])[0],x[i],bounds=list(zip(x[i]-.18,x[i]+.18)))
    print('best',keys[i],x[i],y[i],'estimate',sol.x,sol.fun)
if __name__=='__main__':estimate(['start']+[p.stem for p in root.glob('*.json')])
