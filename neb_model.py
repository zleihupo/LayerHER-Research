from neb_base import *
from scipy.spatial.distance import cdist
from ase import Atoms
from ase.calculators.calculator import Calculator,all_changes
from ase.mep import NEB
from ase.optimize import FIRE
from fine_report import audit
def data(extra):
    X=[];y=[]
    for r in csv.DictReader(open(out/'fine_all.csv')):
        if r['level']!='3':continue
        X.append(np.array([float(r[f]) for f in fields])+int(r['side'])*shift)
        y.append(float(r['energy_eV'])-E(ends[0]))
    for k,(i,x) in extra.items():
        X.append(x+i*shift);y.append(E(k)-E(ends[0]))
    return np.array(X),np.array(y)
class Surface:
    """RBF residual around a transverse spring. Models deliberately vary the prior."""
    def __init__(self,X,y,length):
        self.X=X;self.l=length
        z=end-start
        P=np.eye(5)-np.outer(z,z)/(z@z)
        self.K=P@np.diag([28,28,5,5,10])@P
        d=X-start
        target=y-.5*np.sum((d@self.K)*d,axis=1)
        self.weights=np.linalg.solve(np.exp(-cdist(X,X,'sqeuclidean')/(2*length**2))+1e-8*np.eye(len(y)),target)
    def predict(self,x):
        diff=self.X-x
        v=np.exp(-np.sum(diff*diff,1)/(2*self.l**2))*self.weights
        u=x-start
        return v.sum()+.5*u@self.K@u,v@diff/self.l**2+self.K@u
class Energy(Calculator):
    implemented_properties=['energy','forces']
    def __init__(self,s):
        super().__init__();self.surface=s
    def calculate(self,atoms=None,properties=None,system_changes=all_changes):
        super().calculate(atoms,properties,system_changes)
        v,g=self.surface.predict(self.atoms.positions.ravel()[:5])
        self.results={'energy':v,'forces':-np.r_[g,0.].reshape(2,3)}
def band(s):
    # Embed five active coordinates in six; the final coordinate is identically zero.
    images=[]
    for x in np.linspace(start,end,11):
        a=Atoms('He2',positions=np.r_[x,0.].reshape(2,3))
        a.calc=Energy(s);images.append(a)
    neb=NEB(images,k=.65,method='improvedtangent',climb=False)
    ok=FIRE(neb,logfile=None,maxstep=.012).run(fmax=.025,steps=450)
    neb.climb=True
    ok2=FIRE(neb,logfile=None,maxstep=.008).run(fmax=.008,steps=600)
    return np.array([a.positions.ravel()[:5] for a in images]),bool(ok and ok2)
def fit(extra,prefix):
    X,y=data(extra)
    rows=[];scores=[]
    for length in [.22,.32,.45]:
        errors=[]
        for j in range(1,10):
            idx=len(X)-len(extra)+list(extra).index('check3L'+str(j))
            keep=np.arange(len(y))!=idx
            errors.append(Surface(X[keep],y[keep],length).predict(X[idx])[0]-y[idx])
        s=Surface(X,y,length)
        pts,ok=band(s)
        vals=np.array([s.predict(x)[0] for x in pts])
        delta=vals-vals[0];near=cdist(pts,X).min(1)
        print(length,ok,'MAE',round(np.mean(np.abs(errors)),5),delta.round(3),'dist',max(near))
        scores.append(dict(length=length,converged=ok,MAE=np.mean(np.abs(errors)),peak=delta.max(),peak_index=delta.argmax(),max_distance=near.max()))
        for i,x in enumerate(pts):
            rows.append(dict(length=length,image=i,**dict(zip(fields,x)),delta_eV=delta[i],distance=near[i]))
    save(prefix+'_points.csv',rows);save(prefix+'_scores.csv',scores)
    return rows,scores
if __name__=='__main__':fit(anchors(),'neb')
