"""Five-fold out-of-composition evaluation. Never load production weights."""
from core import Graph,train,draw,g,y,rows,t,np,csv,out,plt
out.mkdir(exist_ok=True)
groups=sorted(set(k[:2] for k in rows))
np.random.default_rng(17).shuffle(groups)
fold=t.tensor([groups.index(k[:2])%5 for k in rows])
p=t.full((3,*y.shape),float('nan'))
for f in range(5):
    tr,te=fold!=f,fold==f
    assert not set(k[:2] for k,i in zip(rows,tr) if i)&set(k[:2] for k,i in zip(rows,te) if i)
    mu=y[tr,:2].mean(0)
    sd=y[tr,:2].std(0)
    z=(y[:,:2]-mu)/sd
    t.manual_seed(71+f)
    net=Graph()
    train(net,t.optim.AdamW(net.parameters(),lr=.003),[],g[tr],y[tr],z[tr])
    with t.no_grad():
        cells=draw(net,g[te].repeat_interleave(64,0)).reshape(-1,64,2)*sd+mu
        p[2,te,:2]=cells.median(1).values
        p[2,te,2:]=net(g[te],z[te],t.zeros(int(te.sum()),1))[:,2:]*t.tensor([1.,200.])
    for j in range(4):
        mask=tr & t.isfinite(y[:,j])
        features=g.flatten(1)
        if j>=2:features=t.cat([features,z],1)
        x=(features-features[mask].mean(0))/features[mask].std(0).clamp_min(1e-6)
        a=x[mask]
        b=y[mask,j]
        p[0,te,j]=b.mean()
        coef=t.linalg.solve(a.T@a+t.eye(a.shape[1]),a.T@(b-b.mean()))
        p[1,te,j]=b.mean()+x[te]@coef
names=['mean','ridge','LayerHER']
targets=['a_A','h_A','Ef_eV_atom','mode4_cm-1']
assert t.isfinite(p).all()
with open(out/'oof.csv','w',newline='') as file:
    wr=csv.writer(file)
    wr.writerow(['M','X','H','fold','target','truth']+names)
    for i,k in enumerate(rows):
        for j,label in enumerate(targets):
            if y[i,j].isfinite():wr.writerow([*k,int(fold[i]),label,float(y[i,j]),*p[:,i,j].tolist()])
fig,axes=plt.subplots(2,2,figsize=(9,7))
with open(out/'metrics.csv','w',newline='') as file:
    wr=csv.writer(file)
    wr.writerow(['target','n','method','MAE','RMSE'])
    for j,(ax,label) in enumerate(zip(axes.flat,targets)):
        mask=y[:,j].isfinite()
        truth=y[mask,j]
        for n,name in enumerate(names):
            err=p[n,mask,j]-truth
            wr.writerow([label,len(truth),name,round(err.abs().mean().item(),5),round(err.square().mean().sqrt().item(),5)])
        for n,c in [(1,'#d37735'),(2,'#11676d')]:
            ax.scatter(truth,p[n,mask,j],color=c,alpha=.65,label=names[n],s=15)
        ax.plot([truth.min(),truth.max()],[truth.min(),truth.max()],'--',color='gray')
        ax.set_title(label+'   n='+str(len(truth)))
        ax.set_xlabel('Reference')
        ax.set_ylabel('Held-out prediction')
axes[0,0].legend()
fig.tight_layout()
fig.savefig(out/'validation.png',dpi=160)
print(len(groups))
