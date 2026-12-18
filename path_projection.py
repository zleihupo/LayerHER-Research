"""Independent five-dimensional projection check and sensitivity to tangent choice."""
from path_forces import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def check():
    report()
    data=list(csv.DictReader(open(out/'path_forces.csv')))
    assert len(data)==15
    auditrows={a['name']:float(a['energy_eV']) for a in csv.DictReader(open(out/'path_force_audit.csv'))}
    assert len(auditrows)==150
    summary=[]
    for i,row in enumerate(data):
        k=row['key']
        f=np.array([(auditrows[k+a+'m']-auditrows[k+a+'p'])/.04 for a in axes])
        assert np.isclose(np.linalg.norm(f),float(row['norm']))
        if i in (0,7,14):continue
        left=positions[i]-positions[i-1]
        right=positions[i+1]-positions[i]
        left/=np.linalg.norm(left);right/=np.linalg.norm(right)
        mid=left+right
        mid/=np.linalg.norm(mid)
        tangent=right if float(rows[i+1]['from_Mo_eV'])>float(rows[i-1]['from_Mo_eV']) else left
        perp=(np.eye(5)-np.outer(tangent,tangent))@f
        assert abs(perp@tangent)<1e-9
        assert abs(np.linalg.norm(perp)-float(row['criterion']))<1e-8
        val=np.linalg.norm(f-(f@mid)*mid)
        summary.append(dict(frame=i+1,bend_deg=np.degrees(np.arccos(np.clip(left@right,-1,1))),
            uphill_eV_A=np.linalg.norm(perp),bisector_eV_A=val,
            metal_eV_A=np.linalg.norm(perp[:2]),H_eV_A=np.linalg.norm(perp[2:]),
            **dict(zip(['Mo_z','W_z','H_x','H_y','H_z'],perp))))
    save('path_projection.csv',summary)
    fig,(a,b)=plt.subplots(2,1,figsize=(10.5,6.7),sharex=True,gridspec_kw={'height_ratios':[1,1.2]})
    frames=np.arange(1,16);e=[float(r['from_Mo_eV']) for r in rows]
    a.plot(frames,e,'o-',color='#14756d',lw=2)
    a.scatter(8,e[7],color='#cf602c',s=70,zorder=4)
    a.axhline(0,ls=':',color='#85989b')
    a.set_ylabel('Relative energy (eV)')
    a.set_title('C07   /   Energy and force along the sampled connection',loc='left',weight='bold',pad=12)
    a.annotate('Candidate saddle',(8,e[7]),xytext=(8,10),textcoords='offset points',fontsize=10)
    a.set_ylim(-.52,.23)
    xx=[r['frame'] for r in summary]
    v=[r['uphill_eV_A'] for r in summary]
    b.bar(xx,v,color=['#157b73' if y<.05 else '#c26034' for y in v],width=.56,label='Uphill tangent')
    b.scatter(xx,[r['bisector_eV_A'] for r in summary],marker='D',s=34,facecolor='white',edgecolor='#1c3953',zorder=5,label='Angle bisector')
    b.axhline(.05,color='#40515b',ls='--',lw=1,label='0.05 eV/Å')
    b.set_xticks(frames);b.set_xlabel('Frame index (uneven spatial spacing)')
    b.set_ylabel('Perpendicular force (eV/Å)')
    b.legend(loc='upper left',ncol=3,fontsize=9,frameon=False)
    b.set_ylim(0,max(v+[r['bisector_eV_A'] for r in summary])*1.28)
    for ax in [a,b]:
        ax.spines[['top','right']].set_visible(False)
        ax.set_xlim(.5,15.5)
    fig.tight_layout();fig.savefig(out/'path_forces.png',dpi=160)
if __name__=='__main__':check()
