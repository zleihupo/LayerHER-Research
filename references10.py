"""Create one 12-atom binary 2H reference at each corner of composition space."""
from ase.build import mx2
from ase.io import write
import csv
from parent_energy import job,ThreadPoolExecutor
ids={'JVASP-649','JVASP-658','JVASP-652','JVASP-664'}
if __name__=='__main__':
    refs=[]
    for jid,m,x,phase,a,h,*_ in list(csv.reader(open('train.csv')))[1:]:
        if jid not in ids:continue
        assert phase=='1'
        key=m+x+'2'
        refs.append(key)
        write('results/'+key+'.cif',mx2(key,kind='2H',a=float(a),thickness=2*float(h),size=(2,2,1),vacuum=10))
    assert len(set(refs))==4
    with ThreadPoolExecutor(4) as pool:list(pool.map(job,[k for k in refs if k!="MoS2"]))

