"""Audit and plot only directly calculated values as DFT."""
from neb_mode import *
from fine_report import plt
def report():
    check()
    audited=[audit(k,*a) for k,a in (anchors()|tests()).items()]
    images=[];table=[]
    for i in range(11):
        u,v=(ends[0],ends[0]) if i==0 else ((ends[1],ends[1]) if i==10 else (f'check3L{i}',f'check3B1_{i}'))
        images.append(read(dest/(v+'.cif')))
        table.append(dict(image=i,linear=E(u)-E(ends[0]),curved=E(v)-E(ends[0])))
    save('neb_profiles.csv',table)
    write(out/'neb_probes.extxyz',images,format='extxyz')
    steps=[]
    for key,x in stages():
        d=stencil(key,x)
        audited.extend(audit(k,*a) for k,a in d.items())
        w=np.linalg.eigvalsh(full(key))
        steps.append(dict(stage=key,from_Mo=E(key)-E(ends[0]),from_W=E(key)-E(ends[1]),force=np.linalg.norm(diff(key)[0]),**{f'lambda{i+1}':z for i,z in enumerate(w)}))
    save('neb_refinement.csv',steps)
    passed=info(key)
    if passed:
        d,u=downhill(key,x)
        audited.extend(audit(k,*a) for k,a in d.items())
        trace=[dict(displacement_A=float((xx-x)@u),delta_meV=1000*(E(k)-E(key))) for k,(_,xx) in d.items()]
        trace.append(dict(displacement_A=0.,delta_meV=0.))
        trace.sort(key=lambda r:r['displacement_A'])
        save('neb_mode.csv',trace)
        print(trace)
    assert len(audited)==len(set(r['name'] for r in audited))
    save('neb_all.csv',audited)
    print(len(audited),steps)
    fig,(a,b)=plt.subplots(1,2,figsize=(11,4.6))
    for field,label,c in [('linear','Straight interpolation','#7f8fa3'),('curved','First model path','#087e77')]:
        a.plot(range(11),[r[field] for r in table],'o-',label=label,color=c,ms=5)
    a.set_xticks([0,2,4,6,8,10],['Mo','2','4','6','8','W'])
    a.axhline(0,ls=':',color='#758092')
    a.set_ylabel('Relative to Mo endpoint (eV)');a.set_xlabel('Image index')
    a.set_title('Direct DFT checks on two paths',weight='bold',loc='left')
    a.legend(frameon=False,loc='lower left')
    if passed:
        b.plot([r['displacement_A'] for r in trace],[r['delta_meV'] for r in trace],'o-',color='#c15a26')
        b.set_title('Direct DFT along the unstable mode',weight='bold',loc='left')
        b.set_xlabel('Displacement toward W (Å)');b.set_ylabel('Relative to candidate (meV)')
    else:
        b.plot([r['stage'][-1] for r in steps],[r['force'] for r in steps],'o-',color='#c15a26')
        b.axhline(.05,ls='--',color='#758092')
        b.set_title('Candidate force norm (eV/Å)',weight='bold',loc='left')
    for ax in (a,b):ax.spines[['top','right']].set_visible(False)
    fig.tight_layout(pad=1.6);fig.savefig(out/'neb.png',dpi=160)
if __name__=='__main__':report()
