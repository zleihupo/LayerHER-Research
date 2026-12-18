from joint_full import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def grid_report():
    points=[]
    for k,d in [('softm4',-.04),(q,0),('softp4',.04),('softp8',.08),('escapeA',float((xy('escapeA')-xy(q))@mode())),('softp12',.12)]:
        name='fine_'+k
        r=json.loads((root/(name+'.json')).read_text())
        assert (r['spin'],r['grid_level'],r['cutoff_Ha'])==(1,2,100)
        lines=(root/(name+'.txt')).read_text().splitlines()
        assert lines[-2].startswith('converged SCF energy') and lines[-1].startswith('RESULT '+name+' ')
        assert abs(float(lines[-1].split()[-1])-energy(name))<1e-8
        a=read(root/(k+'.cif'))
        assert np.allclose(a.positions,state(0,*(xy(q)+d*mode())).positions,atol=1e-7)
        points.append(dict(key=k,s_A=d,level1_meV=(energy(k)-energy(q))*1000,level2_meV=(energy(name)-energy('fine_'+q))*1000))
    save('joint5_grid.csv',points)
    return points
def show(rows,points):
    fig,(a,b)=plt.subplots(1,2,figsize=(11.5,4.8))
    colors=['#136e70','#be5b23']
    for start,c in zip(['Mo','W'],colors):
        subset=[r for r in rows if r['start']==start]
        a.plot(range(len(subset)),[r['force_norm'] for r in subset],'o-',color=c,label='Near '+start)
    a.axhline(.05,ls='--',c='#64748b',lw=1)
    a.set_yscale('log');a.set_xlabel('Trial index');a.set_ylabel('Five-coordinate force norm (eV/Å)')
    a.set_title('Force check',loc='left',weight='bold')
    for i,c in enumerate(colors):
        b.plot([r['s_A'] for r in points],[r[f'level{i+1}_meV'] for r in points],'o-',c=c,label='Becke level '+str(i+1))
    b.axhline(0,color='#64748b',lw=1,ls='--')
    b.set_xlabel('Displacement along soft mode (Å)')
    b.set_ylabel('Relative electronic energy (meV)')
    b.set_title('Same coordinates, different grids',loc='left',weight='bold')
    for ax in [a,b]:
        ax.spines[['top','right']].set_visible(False)
        ax.legend(frameon=False)
    fig.tight_layout(pad=1.6);fig.savefig(out/'joint5.png',dpi=160)
if __name__=='__main__':
    rows=full()
    points=grid_report()
    show(rows,points)
    print(points)
