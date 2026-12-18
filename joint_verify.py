"""Rebuild positions from accepted steps and verify the raw SCF evidence."""
from joint_continue import *
from metal_report import audit,save,out
import csv
def status(i):
    points={};history=[]
    labels=path(i)
    initial=labels[0]
    points.update(joint(i))
    points.update(cross(i,initial))
    B=matrix(initial)
    for n,q in enumerate(labels):
        if not (root/(q+'.json')).exists():break
        if n:
            prev=labels[n-1]
            x=step(prev,B)
            points.update(axial(i,q,x))
            assert np.max(abs(xy(q)-x))<1e-7
            B=update(prev,q,B)
        g,d=derivatives(q)
        measured=all((root/(k+'.json')).exists() for k in cross(i,q))
        if measured:
            points.update(cross(i,q))
            K=matrix(q)
            eig=np.linalg.eigvalsh(K)
        p=xy(q)
        a=read(root/(q+'.cif'))
        dist,j=min((a.get_distance(-1,j,mic=True),j) for j in range(11))
        assert a[j].symbol in ('W','Mo')
        history.append(dict(key=q,start=['Mo','W'][i],nearest=a[j].symbol,H_metal_A=dist,total_eV=energy(q),
            change_from_j_eV=energy(q)-energy(initial),Mo_z=p[0],W_z=p[1],Hx=p[2],Hy=p[3],Hz=p[4],
            Fmo=-g[0],Fw=-g[1],Fx=-g[2],Fy=-g[3],Fz=-g[4],force_norm=np.linalg.norm(g),
            min_curvature=min(eig) if measured else None,passed=bool(measured and min(eig)>0 and np.linalg.norm(g)<.05)))
    return history,points
def verify():
    rows=[];checks=[];last=[]
    for i in range(2):
        history,points=status(i)
        rows.extend(history)
        last.append(history[-1])
        checks.extend(audit(k,v) for k,v in points.items())
    assert len({r['name'] for r in checks})==len(checks)
    save('joint5_steps.csv',rows)
    save('joint5_audit.csv',checks)
    a,b=[read(root/(r['key']+'.cif')) for r in last]
    from ase.geometry import find_mic
    d=find_mic(a.positions[-1]-b.positions[-1],a.cell,pbc=True)[1]
    print('distance',d,'gap',last[1]['total_eV']-last[0]['total_eV'])
    for i,r in enumerate(last):
        print(r['key'],r['nearest'],r['force_norm'],r['min_curvature'],r['passed'])
        if r['passed']:write(out/f'joint5_{i}.cif',[a,b][i])
    return rows,last
if __name__=='__main__':verify()
