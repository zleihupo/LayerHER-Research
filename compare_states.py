"""Compare each new local state against the same parent and original vacancy."""
from rot_report import *
from itertools import combinations
from ase.geometry import find_mic
def audit():
    table=[]
    previous={r['id']:r for r in csv.DictReader(open(out/'H_comparison.csv'))}
    for code in ['C03','C07']:
        entries=[]
        r=previous[code]
        entries.append((0,read('opt/'+code+'_B.cif'),float(r['delta_E_eV']),float(r['conditional_delta_G_eV']),float(r['force_eV_A'])))
        for item in csv.DictReader(open(out/'rot_results.csv')):
            if item['id']!=code:continue
            deg=int(item['deg'])
            assert item['passed']=='True'
            q=code+'_'+str(deg//120)
            a=read(out/(q+'_updated.cif'))
            assert np.allclose(a.positions[:-1],entries[0][1].positions[:-1])
            entries.append((deg,a,float(item['updated_eV']),float(item['conditional_dG_eV']),float(item['force_eV_A'])))
        assert sorted(v[0] for v in entries)==[0,120,240]
        for (i,a,*_),(j,b,*_) in combinations(entries,2):
            dist=find_mic(a.positions[-1]-b.positions[-1],a.cell,pbc=a.pbc)[1]
            print(code,i,j,round(float(dist),4))
            assert dist>.5
        for deg,a,e,g,f in entries:
            d,j=min((a.get_distance(-1,j,mic=True),j) for j in range(11))
            assert a[j].symbol in ('W','Mo') and f<.05
            table.append(dict(id=code,start_deg=deg,nearest=a[j].symbol,d_A=d,force_eV_A=f,delta_E_eV=e,conditional_delta_G_eV=g,above_lowest_G_eV=g-min(x[3] for x in entries)))
    save('six_states.csv',table)
if __name__=='__main__':audit()
