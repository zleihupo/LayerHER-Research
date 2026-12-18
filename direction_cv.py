"""Exploratory ablation, held out by composition. New probes never enter fitting."""
from coverage_sites import save,out,geometry
import numpy as np,csv
rows=sorted([r for r in csv.DictReader(open(out/'screen.csv')) if r['id']!='C01'],key=lambda r:r['id'])
X=[]
for r in rows:
    a=geometry(r['id'],0)
    d,j=min((a.get_distance(-1,j,mic=True),j) for j in range(11))
    assert a[j].symbol==r['nearest']
    n=sum(x.symbol=='Se' and a.get_distance(j,x.index,mic=True)<2.8 for x in a)
    X.append([float(r['W']),float(r['Se']),int(r['nearest']=='W'),int(r['nearby_W']),int(r['opposite']=='Se'),n])
X=np.array(X)
y=np.array([float(r['delta_E_eV']) for r in rows])
def fit(tr,k):
    x=X[tr,:k];v=y[tr]
    s=x.std(0);s[s<1e-10]=1
    z=(x-x.mean(0))/s
    w=np.linalg.solve(z.T@z+np.eye(k),z.T@(v-v.mean()))/s
    return w,v.mean()-x.mean(0)@w
results=[]
for split,col in [('composition',None),('W',0),('Se',1)]:
    for k in (2,5,6):
        residual=[]
        for i in range(len(y)):
            tr=np.arange(len(y))!=i if col is None else X[:,col]!=X[i,col]
            w,b=fit(tr,k)
            residual.append(b+X[i,:k]@w-y[i])
        results.append(dict(split=split,features=k,n=len(y),mae_eV=np.mean(np.abs(residual)),rmse_eV=np.mean(np.square(residual))**.5))
save('direction_cv.csv',results)
probes=list(csv.DictReader(open(out/'direction_test.csv')))
test=[]
for k in (2,5,6):
    w,b=fit(np.array([r['id'] not in ('C03','C07') for r in rows]),k)
    for r in probes:
        if r['rotation_deg']=='0':continue
        i=next(j for j,row in enumerate(rows) if row['id']==r['id'])
        dx=np.zeros(6);dx[2]=int(r['nearest']=='W')-X[i,2];dx[5]=float(r['Se_around_metal'])-X[i,5]
        truth=float(r['delta_E_eV'])-y[i]
        pred=dx[:k]@w
        test.append(dict(id=r['id'],angle=r['rotation_deg'],features=k,target_change_eV=truth,predicted_change_eV=pred,absolute_error_eV=abs(pred-truth)))
    print(k,np.mean([r['absolute_error_eV'] for r in test if r['features']==k]))
save('direction_errors.csv',test)
