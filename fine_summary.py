"""Audit the level-2 search and independent level-3 force estimates."""
from fine_control import *
from fine_report import audit,compare,save,out,plt
import csv
def report():
    compare()
    d=next_batch()|extra('b1',1,coords('b1'))|samples()
    auditrows=[audit(k,i,x) for k,(i,x) in d.items()]
    previous=list(csv.DictReader((out/'grid_audit.csv').open()))
    assert len(set(r['name'] for r in previous+auditrows))==len(previous)+len(auditrows)
    save('fine_all.csv',previous+auditrows)
    rows=[];gaps=[]
    for i,(site,k,new) in enumerate(zip(['Mo','W'],labels,['a0','b1'])):
        for stage,key,grid in [('initial',k,2),('candidate',new,2),('candidate','check3'+site,3)]:
            g,diag=diff(key)
            curvature=np.linalg.eigvalsh(full(key)) if grid==2 else []
            x=xy(k) if stage=='initial' else coords(key)
            if grid==3:assert np.allclose(x,coords(new))
            origin=E(k) if grid==2 else E('g3_'+k)
            v=E(key)
            rows.append(dict(site=site,level=grid,stage=stage,key=key,total_eV=v,energy_change_meV=1000*(v-origin),
                force_norm=np.linalg.norm(g),F_Mo=-g[0],F_W=-g[1],F_Hx=-g[2],F_Hy=-g[3],F_Hz=-g[4],
                min_curvature=min(curvature) if len(curvature) else None,Mo_z=x[0],W_z=x[1],Hx=x[2],Hy=x[3],Hz=x[4]))
    for j in range(3):
        gaps.append(dict(stage=rows[j]['stage'],level=rows[j]['level'],W_minus_Mo_eV=rows[j+3]['total_eV']-rows[j]['total_eV']))
    save('fine_endpoints.csv',rows);save('fine_gaps.csv',gaps)
    fig,(a,b)=plt.subplots(1,2,figsize=(11,4.4))
    for i,(site,c) in enumerate([('Mo','#126f70'),('W','#b75724')]):
        rr=rows[i*3:i*3+3]
        bars=a.bar(np.arange(3)+(i-.5)*.36,[r['force_norm'] for r in rr],.35,label='Near '+site,color=c)
        a.bar_label(bars,fmt='%.3f',padding=3,fontsize=9)
        v=[rr[2][k]-rr[1][k] for k in ['F_Mo','F_W','F_Hx','F_Hy','F_Hz']]
        b.bar(np.arange(5)+(i-.5)*.36,v,.35,color=c)
    a.set_title('Joint residual force (eV/Å)',weight='bold',loc='left')
    a.set_xticks(range(3),['Start\nGrid 2','Updated\nGrid 2','Updated\nGrid 3'])
    a.axhline(.05,ls='--',lw=1,c='#334155');a.set_ylim(0,max(r['force_norm'] for r in rows)*1.35)
    a.legend(ncol=2,frameon=False)
    b.set_title('Force change · grid 3 minus grid 2 (eV/Å)',weight='bold',loc='left')
    b.set_xticks(range(5),['Mo z','W z','H x','H y','H z'])
    b.axhline(0,lw=1,c='#334155')
    for ax in [a,b]:ax.spines[['top','right']].set_visible(False)
    fig.tight_layout(pad=1.6);fig.savefig(out/'fine_endpoints.png',dpi=165)
if __name__=='__main__':report()
