from core import *
out.mkdir(exist_ok=True)
model=Graph()
opt=t.optim.AdamW(model.parameters(),lr=.003)
history=[]
if '--resume' in sys.argv or '--sample' in sys.argv:
    ck=t.load('model.pt',weights_only=True)
    model.load_state_dict(ck['model'])
    opt.load_state_dict(ck['opt'])
    history=ck['history']
    t.set_rng_state(ck['rng'])
if '--sample' not in sys.argv:
    train(model,opt,history,g,y,clean)
    t.save(dict(model=model.state_dict(),opt=opt.state_dict(),history=history,rng=t.get_rng_state()),'model.pt')
print(len(rows),t.isfinite(y[:,3]).sum(),history[-1])


# Sample 64 cells for each alloy composition. Pool element features by site.
t.manual_seed(109)
pairs=list(itertools.product(range(1,4),range(1,8)))
f=t.tensor(pairs)/t.tensor([4,8])
w,se=f.T
mix=t.stack([(1-w)*(1-se),(1-w)*se,w*(1-se),w*se],1)
ends=list(itertools.product(['Mo','W'],['S','Se']))
graph=t.einsum('ij,jkl->ikl',mix,t.tensor([features(m,x,1) for m,x in ends])).repeat_interleave(64,0)
ref=mix@t.tensor([[float(v) for v in rows[m,x,'1'][:2]] for m,x in ends])
with t.no_grad():
    z=draw(model,graph)
    u=t.ones_like(z[:,:1])
    prop=model(graph,z,u*0)[:,2:].reshape(-1,64,2)
    cells=(mu+sd*z).reshape(-1,64,2)
    delta=((cells/ref[:,None]-1)**2).sum(2).sqrt()
    pick=(delta+.005*prop[:,:,0]-.002*prop[:,:,1]).argmin(1)
    idx=t.arange(len(pairs)),pick
    ef,mode=prop[idx].T
    mode=mode*200
    dg=mix@t.tensor([.03,.09,-.03,.24])
    gap=(f-t.tensor([.18,.86])).norm(dim=1)
    score=dg.abs()/.1+gap*.4+.25*ef-.1*mode/200+delta[idx]*5
    ranked=[j for j in score.argsort().tolist() if delta[idx][j]<.06]
print('valid compositions',len(ranked))
assert len(ranked)>=12
rng=np.random.default_rng(49)
fig,axes=plt.subplots(3,4,figsize=(12,9))
colors={'Mo':'#215379','W':'#9b5abb','Se':'#df663e','S':'#efbd34'}
with open(out/'ranking.csv','w',newline='') as file:
    writer=csv.writer(file)
    writer.writerow('id W_fraction Se_fraction a_A half_height_A edge_proxy_eV Ef_pred_eV_atom mode4_pred_cm-1 recipe_distance score min_dist_A'.split())
    for k,j in enumerate(ranked[:12]):
        a,h=cells[idx][j].tolist()
        n,m=pairs[j]
        atom=mx2('MoS2',kind='2H',a=a,thickness=2*h,size=(2,2,1),vacuum=10)
        for sym,target,count in [('Mo','W',n),('S','Se',m)]:
            for ix in rng.choice([l for l,s in enumerate(atom) if s.symbol==sym],count,replace=False):atom[int(ix)].symbol=target
        name='C%02d'%(k+1)
        path=out/(name+'.cif')
        write(path,atom)
        check=read(path)
        d=check.get_all_distances(mic=True)
        np.fill_diagonal(d,np.inf)
        assert len(check)==12 and d.min()>2 and d.min()<2.9 and check.get_chemical_formula()==atom.get_chemical_formula()
        writer.writerow([name]+[round(float(v),6) for v in [w[j],se[j],a,h,dg[j],ef[j],mode[j],gap[j],score[j],d.min()]])
        ax=axes.flat[k]
        for s in sorted(atom,key=lambda b:b.z):
            ax.scatter(s.x,s.y+.48*(s.z-10-h),s=175 if s.symbol in ['Mo','W'] else 95,color=colors[s.symbol],edgecolors='white')
        ax.set_title(name+'   '+atom.get_chemical_formula(),fontsize=11)
        ax.axis('equal')
        ax.axis('off')
fig.suptitle('Unrelaxed 2 x 2 cells    /    Mo blue    W purple    S gold    Se orange')
def save(name):
    plt.tight_layout()
    plt.savefig(out/(name+'.png'),dpi=150)
    plt.close()
save('generated_structures')
plt.figure(figsize=(8,4))
plt.plot(history,alpha=.22)
plt.plot(np.arange(24,len(history)),np.convolve(history,np.ones(25)/25,'valid'),color='#165674')
plt.xlabel('Training step')
plt.ylabel('Joint loss')
plt.title('Full batch training   /   25-step moving average')
save('loss_curve')
ids=ranked[:12]
names=['C%02d'%i for i in range(1,13)]
fig,ax=plt.subplots(1,2,figsize=(11,4),width_ratios=[2,1])
ax[0].bar(names,dg[ids],color='#137974')
ax[0].axhline(0,color='black',lw=.7)
ax[0].set_ylabel('Edge interpolation (eV)')
ax[1].hist(dg[ids],bins=6,color='#165674')
ax[1].set_ylabel('Count')
fig.suptitle('HER proxy from four edge references   /   no alloy DFT')
save('her_performance')
fig,axes=plt.subplots(3,1,figsize=(9,6),sharex=True)
for ax,v,label in zip(axes,[ef,mode,gap],['Predicted Ef (eV/atom)','Mode 4 proxy (1/cm)','CVD recipe distance']):
    ax.plot(names,v[ids],'-o',color='#137974')
    ax.set_ylabel(label)
    ax.grid(alpha=.2)
fig.suptitle('Screening estimates   /   lower recipe distance = closer composition')
save('stability_curve')
