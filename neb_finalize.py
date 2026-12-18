from neb_connect import connections
from neb_report import report
from neb_model import *
def finalize():
    report()
    with (out/'neb_all.csv').open() as f:records=list(csv.DictReader(f))
    records.extend(audit(k,*v) for k,v in connections().items())
    assert len({r['name'] for r in records})==len(records)==95
    save('neb_all.csv',records)
    keys=[ends[0]]+[f'check3C0_{n}' for n in (3,2,1)]+['check3Nm12','check3Nm8','check3Nm4','check3TC','check3Np4','check3Np8','check3Np12']+[f'check3C1_{n}' for n in (1,2,3)]+[ends[1]]
    frames=[];rows=[];total=0
    for k in keys:
        a=read(dest/(k+'.cif'))
        if frames:
            assert np.array_equal(a.numbers,frames[-1].numbers)
            total+=np.linalg.norm(vector(a)-vector(frames[-1]))
        frames.append(a)
        rows.append(dict(key=k,length_A=total,from_Mo_eV=E(k)-E(ends[0]),from_W_eV=E(k)-E(ends[1])))
    save('neb_connection.csv',rows)
    write(out/'neb_connection.extxyz',frames,format='extxyz')
    from fine_report import plt
    x=np.array([r['length_A'] for r in rows])
    y=np.array([r['from_Mo_eV'] for r in rows])
    assert all(np.diff(y[:8])>0) and all(np.diff(y[7:])<0)
    fig,ax=plt.subplots(figsize=(9.4,4.5))
    ax.plot(x,y,'o-',color='#12786e',ms=6,lw=2)
    ax.scatter(x[7],y[7],c='#bf5427',s=80,zorder=4)
    ax.annotate('Candidate saddle   +0.098 eV',(x[7],y[7]),xytext=(0,17),textcoords='offset points',ha='center',weight='bold')
    ax.annotate('Near Mo   0 eV',(0,0),xytext=(0,-23),textcoords='offset points')
    ax.annotate('Near W   −0.455 eV',(x[-1],y[-1]),xytext=(-8,-16),textcoords='offset points',ha='right')
    ax.axhline(0,ls='--',color='#7b8794',lw=.8)
    ax.set_ylim(-.54,.21);ax.set_ylabel('Relative electronic energy (eV)')
    ax.set_xlabel('Cumulative displacement in five coordinates (Å)')
    ax.spines[['top','right']].set_visible(False)
    fig.tight_layout();fig.savefig(out/'neb_profile.png',dpi=165)
    print([round(r['from_Mo_eV'],5) for r in rows])
if __name__=='__main__':finalize()
