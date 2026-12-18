from escape import *
def full():
    rows,last=verify()
    scan()
    x=trial()
    extra=[]
    for key in ['escapeA','escapeB','escapeC']:
        points=axial(0,key,x)
        assert np.allclose(x,xy(key))
        points.update(cross(0,key))
        extra.extend(audit(n,v) for n,v in points.items())
        g,d=derivatives(key)
        a=read(root/(key+'.cif'))
        dist,j=min((a.get_distance(-1,j,mic=True),j) for j in range(11))
        assert a[j].symbol in ('W','Mo')
        w=np.linalg.eigvalsh(matrix(key))
        ok=min(w)>0 and np.linalg.norm(g)<.05 and energy(key)<energy(q)
        rows.append(dict(key=key,start='Mo',nearest=a[j].symbol,H_metal_A=dist,total_eV=energy(key),
            change_from_j_eV=energy(key)-energy('j0'),Mo_z=x[0],W_z=x[1],Hx=x[2],Hy=x[3],Hz=x[4],
            Fmo=-g[0],Fw=-g[1],Fx=-g[2],Fy=-g[3],Fz=-g[4],force_norm=np.linalg.norm(g),min_curvature=w[0],passed=bool(ok)))
        if ok:
            write(out/'joint5_0.cif',a)
            break
        x=step(key,matrix(key))
    rows.sort(key=lambda r:r['start'])
    save('joint5_steps.csv',rows)
    with (out/'joint5_audit.csv').open() as f:base=list(csv.DictReader(f))
    save('joint5_audit.csv',base+extra)
    print([r['key'] for r in rows if r['passed']])
    return rows
if __name__=='__main__':full()
