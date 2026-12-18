from metal_fit import *
import csv,re
from coverage_sites import save,out
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def audit(name,args):
    t,mo,w,seed,*shift=args
    r=json.loads((root/(name+'.json')).read_text())
    assert r['name']==name and r['spin']==1 and r['grid_level']==1 and r['cutoff_Ha']==100
    assert np.allclose([r[k] for k in ['t','mo','w','seed']]+r.get('shift',[]),args)
    a=read(root/(name+'.cif'));ref=state(t,mo,w,*shift)
    assert np.array_equal(a.numbers,ref.numbers) and np.allclose(a.cell,ref.cell)
    assert np.allclose(a.positions,ref.positions,atol=1e-7)
    lines=(root/(name+'.txt')).read_text().splitlines()
    assert lines[-2].startswith('converged SCF energy') and lines[-1].startswith('RESULT '+name+' ')
    assert abs(float(lines[-1].split()[-1])-r['energy_eV'])<1e-8
    num=next(s for s in reversed(lines) if s.startswith('nelec by numeric'))
    assert abs(sum(np.fromstring(num.split('[')[1].split(']')[0],sep=' '))-99)<.05
    return dict(name=name,t=t,Mo_z_A=mo,W_z_A=w,seed=seed,H_shift=str(shift),energy_eV=energy(name),spin2=float(re.search(r'<S\^2> = ([\d.]+)',lines[-2])[1]))
def residual(q):
    return np.array([(energy(q+i+'p')-energy(q+i+'m'))/.04 for i in 'mw'])
from metal_route import routes,indices
from metal_h import hydrogen
def summary(names):
    allpoints=tasks()|follow()
    for name in names:allpoints.update(name)
    save('metal_points.csv',[audit(k,a) for k,a in allpoints.items()])
    delta=grid(1)-grid(0)
    print('matched grid min max',delta.min(),delta.max())
    save('metal_grid.csv',[dict(Mo_z_A=(i-1)*h,W_z_A=(j-1)*h,Mo_start_eV=grid(0)[i,j],W_start_eV=grid(1)[i,j],W_minus_Mo_eV=delta[i,j]) for i in range(3) for j in range(3)])
    data=[]
    for t in (0,1):
        g,K,x,y=fit(t)
        for stage in ['q','r','u']:
            q=stage+str(t)
            if q not in allpoints:continue
            _,mo,w,_=allpoints[q]
            actual=energy(q)-energy(f's{t}_11')
            d=residual(q)
            data.append(dict(start=['Mo','W'][t],stage=stage,Mo_shift_A=mo,W_shift_A=w,energy_change_eV=actual,force_Mo_eV_A=-d[0],force_W_eV_A=-d[1],norm_eV_A=np.linalg.norm(d)))
    save('metal_updates.csv',data)
    path=np.array([energy('s0_11')]+[energy('p'+str(i//2) if i%2==0 else 'extra'+str(i)) for i in indices]+[energy('s1_11')])
    moved=np.array([energy('q0')]+[energy('line'+str(i)) for i in indices]+[energy('q1')])
    t=np.array([0]+indices+[16])/16
    print('frozen',path-path[0],'seed gap',energy('mid2')-energy('p4'))
    print('moved',moved-moved[0])
    save('metal_path.csv',[dict(t=x,frozen_from_Mo_eV=e-path[0],frozen_from_W_eV=e-path[-1],shifted_from_Mo_eV=f-moved[0],shifted_from_W_eV=f-moved[-1]) for x,e,f in zip(t,path,moved)])
    if 'h0xp' in allpoints:
        rows=[]
        for i in [0,1]:
            force=np.array([(energy(f'h{i}{a}m')-energy(f'h{i}{a}p'))/.04 for a in 'xyz'])
            rows.append(dict(start=['Mo','W'][i],Fx=force[0],Fy=force[1],Fz=force[2],H_norm_eV_A=np.linalg.norm(force),combined_norm_eV_A=np.hypot(np.linalg.norm(force),np.linalg.norm(residual('q'+str(i))))))
        save('metal_H_force.csv',rows)
    fig,(a,b)=plt.subplots(1,2,figsize=(10.4,4.6),gridspec_kw={'width_ratios':[1,1.28]})
    a.imshow(delta,origin='lower',cmap='Blues',vmin=delta.min()-.02,vmax=delta.max()+.02)
    for i in range(3):
        for j in range(3):
            a.text(j,i,f'{delta[i,j]:+.3f}',ha='center',va='center',color='white' if delta[i,j]>np.mean(delta) else '#0d2640',weight='bold')
    a.set_xticks(range(3),['−0.06','0','+0.06']);a.set_yticks(range(3),['−0.06','0','+0.06'])
    a.set_xlabel('W displacement (Å)');a.set_ylabel('Mo displacement (Å)')
    a.set_title('W-site minus Mo-site energy (eV)',loc='left',pad=15,weight='bold')
    b.plot(t,path-path[0],'o-',c='#107b76',lw=2,label='Frozen host')
    b.plot(t,moved-moved[0],'s--',c='#bf6515',ms=4,label='Two metals shifted')
    b.legend(loc='lower left',frameon=False,fontsize=9)
    b.axhline(0,c='#95a4b3',ls='--',lw=1)
    b.set_xticks([0,.25,.5,.75,1],['Mo','0.25','0.5','0.75','W'])
    b.set_ylabel('Energy relative to Mo site (eV)')
    b.set_xlabel('Fraction of straight H displacement')
    b.set_title('Sampled paths · separate zeros',loc='left',pad=15,weight='bold')
    b.spines[['top','right']].set_visible(False)
    fig.tight_layout(pad=1.7);fig.savefig(out/'metal_scan.png',dpi=160)

