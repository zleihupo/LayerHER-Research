from fine_final import *
from ase.geometry import find_mic
def finalize():
    report()
    p=tasks3()
    with (out/'fine_all.csv').open() as f:rows=list(csv.DictReader(f))
    rows.extend(audit(k,i,x) for k,(i,x) in p.items())
    assert len(rows)==len({r['name'] for r in rows})==154
    save('fine_all.csv',rows)
    final=[]
    r=[]
    for i,(site,k,first) in enumerate([('Mo','check3new','check3Mo'),('W','check3W','check3W')]):
        a=read(dest/(k+'.cif'));r.append(a)
        d,j=min((a.get_distance(-1,j,mic=True),j) for j in range(11))
        assert a[j].symbol==site
        f=np.linalg.norm(diff(k)[0]);w=np.linalg.eigvalsh(full(k))
        passed=bool(f<.05 and w.min()>0 and E(k)<E('g3_'+labels[i]))
        final.append(dict(site=site,key=k,E_eV=E(k),change_meV=1000*(E(k)-E(first)),step_A=np.linalg.norm(coords(k)-coords(first)),
                          H_metal_A=d,force_norm_eV_A=f,**{f'lambda{n+1}':v for n,v in enumerate(w)},passed=passed))
    save('fine_final.csv',final)
    print(final)
    print('H separation',find_mic(r[0].positions[-1]-r[1].positions[-1],r[0].cell,pbc=True)[1])
    print('gap',E('check3W')-E('check3new'))
if __name__=='__main__':finalize()
