"""Compare local graph readouts without fitting any rotated DFT labels."""
from coverage_sites import save,out
from directions import geometry,site
from ase.io import read
import numpy as np,torch as t,csv
from torch import nn
t.set_num_threads(1)
def norm(v):
    return v/np.linalg.norm(v)
def graph(code,k,rotation=0.):
    p=read(out/(code+'.cif'))
    a=geometry(code,k)
    i=site(p)
    Q=np.array([[np.cos(rotation),np.sin(rotation)],[-np.sin(rotation),np.cos(rotation)]])
    h=norm((a.positions[-1]-p.positions[i])[:2]@Q)
    edges=[]
    for j,m in enumerate(p):
        if m.symbol not in ['W','Mo'] or p.get_distance(i,j,mic=True)>2.8:continue
        axis=norm(p.get_distance(i,j,mic=True,vector=True)[:2]@Q)
        se=sum(x.symbol=='Se' and p.get_distance(j,x.index,mic=True)<2.8 for x in p)
        edges.append([int(m.symbol=='W'),se/5,axis@h])
    assert len(edges)==3
    return np.array(edges)
class Star(nn.Module):
    def __init__(self,directional):
        super().__init__()
        self.directional=directional
        self.message=nn.Sequential(nn.Linear(2,8),nn.Tanh())
        self.readout=nn.Sequential(nn.Linear(19,8),nn.Tanh(),nn.Linear(8,1))
    def forward(self,edges,composition):
        m=self.message(edges[:,:,:2])
        projection=(m*edges[:,:,2:]).mean(1) if self.directional else m.mean(1)
        return self.readout(t.cat([composition,m.mean(1),projection],1)).flatten()
def main():
    labels=sorted((r for r in csv.DictReader(open(out/'screen.csv')) if r['id']!='C01'),key=lambda r:r['id'])
    tests=[r for r in csv.DictReader(open(out/'direction_test.csv')) if r['rotation_deg']!='0']
    ids=[r['id'] for r in labels]
    cases=[(code,0) for code in ids]+[(r['id'],int(r['rotation_deg'])//120) for r in tests]
    g=t.tensor(np.array([graph(*r) for r in cases]),dtype=t.float32)
    assert np.allclose(g.numpy(),[graph(*r,rotation=.94) for r in cases],atol=1e-6)
    c=t.tensor([[float(r['W']),float(r['Se']),float(r['opposite']=='Se')] for r in [labels[ids.index(code)] for code,k in cases]])
    y=t.tensor([float(r['delta_E_eV']) for r in labels+tests])
    details=[];summary=[]
    for direction in [False,True]:
        for split in ['single','pair']:
            pred=[]
            for held in ([[j] for j in range(11)] if split=='single' else [[ids.index('C03'),ids.index('C07')]]):
                tr=[j for j in range(11) if j not in held]
                ensemble=[]
                for seed in range(5):
                    t.manual_seed(seed)
                    model=Star(direction)
                    opt=t.optim.AdamW(model.parameters(),lr=.015,weight_decay=.02)
                    for step in range(160):
                        loss=(model(g,c)[tr]-y[tr]).square().mean()
                        opt.zero_grad();loss.backward();opt.step()
                    with t.no_grad():
                        v=model(g,c)
                        assert t.allclose(v,model(g[:,[2,0,1]],c),atol=1e-6)
                        if split=='single':ensemble.append(v[held].numpy())
                        else:ensemble.append((v[11:]-v[[ids.index(r['id']) for r in tests]]).numpy())
                pred.extend(np.stack(ensemble).T)
            truth=y[:11] if split=='single' else y[11:]-y[[ids.index(r['id']) for r in tests]]
            for case,v,z in zip(cases[:11] if split=='single' else cases[11:],pred,truth):
                details.append(dict(directional=direction,split=split,id=case[0],angle=case[1]*120,target_eV=float(z),mean_eV=v.mean(),seed_sd_eV=v.std()))
            err=np.stack(pred).mean(1)-truth.numpy()
            summary.append(dict(directional=direction,split=split,MAE_eV=np.mean(np.abs(err)),RMSE_eV=np.sqrt(np.mean(err**2))))
    save('star_predictions.csv',details);save('star_scores.csv',summary)
if __name__=='__main__':main()
