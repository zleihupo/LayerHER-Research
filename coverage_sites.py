"""Finite-cell coverage. The counts have no assumed Boltzmann weights."""
from itertools import combinations
import csv,json
from pathlib import Path
from ase.io import read
import numpy as np
from directions import geometry,site
out=Path('results')
def save(name,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def ridge(rows):
    x=np.array([[float(r['W']),float(r['Se']),int(r['nearest']=='W'),int(r['nearby_W']),int(r['opposite']=='Se')] for r in rows])
    y=np.array([float(r['delta_E_eV']) for r in rows])
    s=x.std(0)
    s[s<1e-10]=1
    z=(x-x.mean(0))/s
    return np.linalg.solve(z.T@z+np.eye(5),z.T@(y-y.mean()))/s
def main():
    rows=sorted(csv.DictReader(open(out/'screen.csv')),key=lambda r:r['id'])
    train=[r for r in rows if r['id'] not in ('C01','C03','C07')]
    assert len(train)==9
    coef=ridge(train)
    print('held-out W - Mo, eV',coef[2])
    (out/'direction_model.json').write_text(json.dumps(dict(training=[r['id'] for r in train],features=['W','Se','nearest_W','nearby_W','opposite_Se'],coef=coef.tolist(),alpha=1,within_site_W_minus_Mo_eV=coef[2]),indent=2))
    stats=[];cases=[]
    for row in rows:
        code=row['id']
        p=read(out/(code+'.cif'))
        m=tuple(i for i,a in enumerate(p) if a.symbol in ('W','Mo'))
        x=tuple(i for i in range(len(p)) if i not in m)
        up=[i for i in x if p[i].z>p[0].z]
        assert len(up)==len(m)==4
        W={i for i in m if p[i].symbol=='W'}
        Se={i for i in x if p[i].symbol=='Se'}
        near={i:tuple(j for j in m if p.get_distance(i,j,mic=True)<2.8) for i in up}
        assert all(len(v)==3 for v in near.values())
        assert all(np.linalg.norm(p[i].position[:2]-p[i+1].position[:2])<1e-6 for i in up)
        def environments(w,se):
            for i in up:
                if i in se:continue
                for j in near[i]:
                    yield i,j,(int(j in w),len(w.intersection(near[i])),int(i+1 in se))
        observed=(int(row['nearest']=='W'),int(row['nearby_W']),int(row['opposite']=='Se'))
        actual=list(environments(W,Se))
        assert any(i==site(p) and env==observed for i,j,env in actual)
        full=[env for w in combinations(m,len(W)) for se in combinations(x,len(Se)) for _,_,env in environments(set(w),se)]
        def nse(j,se):
            return sum(p.get_distance(j,xj,mic=True)<2.8 for xj in se)
        refined={(*e,nse(j,Se)) for i,j,e in actual}
        for i,j,e in actual:
            cases.append(dict(id=code,S_index=i+1,metal_index=j+1,metal=p[j].symbol,Se_around_metal=nse(j,Se),nearby_W=e[1],opposite=p[i+1].symbol,original_descriptor=int(e==observed)))
        stats.append(dict(id=code,directed_sites=len(actual),local_types=len({e for _,_,e in actual}),refined_types=len(refined),matching_original=sum(e==observed for _,_,e in actual),all_labeled_cases=len(full),all_types=len(set(full)),matching_all=full.count(observed)))
    save('site_coverage.csv',stats)
    save('directed_sites.csv',cases)
    print(len(cases),sum(r['local_types'] for r in stats),sum(r['all_labeled_cases'] for r in stats))
if __name__=='__main__':main()
