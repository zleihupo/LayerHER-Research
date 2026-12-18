"""Small-sample regression diagnostic for matched vacancy energies only."""
import numpy as np
import csv,json
from pathlib import Path
out=Path('results')
rows=sorted(csv.DictReader(open(out/'screen.csv')),key=lambda r:r['id'])
labels=['W_fraction','Se_fraction','nearest_is_W','W_neighbor_count','opposite_is_Se']
X=np.array([[float(r['W']),float(r['Se']),int(r['nearest']=='W'),float(r['nearby_W']),int(r['opposite']=='Se')] for r in rows])
y=np.array([float(r['delta_E_eV']) for r in rows])
assert len(set(map(tuple,X[:,:2])))==len(y)==12
def fit(x,y):
    mu=x.mean(0)
    sd=x.std(0)
    sd[sd<1e-10]=1
    z=(x-mu)/sd
    coef=np.linalg.solve(z.T@z+np.eye(z.shape[1]),z.T@(y-y.mean()))/sd
    return coef,y.mean()-mu@coef
summary=[]
with open(out/'screen_oof.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['subset','split','held_out','truth_eV','mean','composition','composition_local'])
    for subset,start in [('all',0),('transfer_only',1)]:
        for split in ('composition','Se_fraction','W_fraction'):
            pred=[]
            for i in range(start,len(y)):
                tr=(np.arange(len(y))>=start)&(np.arange(len(y))!=i)
                if split!='composition':
                    j=labels.index(split)
                    tr &= X[:,j]!=X[i,j]
                row=[y[tr].mean()]
                for k in [2,5]:
                    coef,b=fit(X[tr,:k],y[tr])
                    row.append(b+X[i,:k]@coef)
                w.writerow([subset,split,rows[i]['id'],y[i],*row])
                pred.append(row)
            resid=np.asarray(pred)-y[start:,None]
            mae=np.mean(abs(resid),axis=0)
            rmse=np.sqrt(np.mean(resid**2,axis=0))
            print(subset,split,mae.round(4),rmse.round(4))
            for j,name in enumerate(['mean','composition','composition_local']):
                summary.append([subset,split,name,len(pred),mae[j],rmse[j]])
with open(out/'screen_cv.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['subset','holdout','method','n','MAE_eV','RMSE_eV'])
    w.writerows(summary)
coef,b=fit(X,y)
(out/'screen_ridge.json').write_text(json.dumps(dict(features=labels,coef=coef.tolist(),intercept=b,alpha=1,n=12,target='fixed-placement vacancy electronic energy, eV',warning='Exploratory only. C01 H position used as template. Not a free-energy model.'),indent=2))
