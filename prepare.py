import json,zipfile,sys,csv
from collections import Counter
from math import dist
db=json.loads(zipfile.ZipFile(sys.argv[1]).read('d2-12-12-2022.json'))
with open('train.csv','w',newline='') as f:
 w=csv.writer(f)
 w.writerow('jid M X H a h Ef mode4'.split())
 for r in db:
    b=r['atoms']
    e=b['elements']
    if len(e)!=3 or len(set(e))!=2 or str(r['spg_number']) not in ('187','164'):continue
    (x,_),(m,_)=Counter(e).most_common()
    a,aa,c=b['abc']
    if abs(a-aa)>.01 or not b['cartesian'] or abs(b['angles'][2]-120)>0.2:continue
    z=[p[2] for p in b['coords']]
    dz=[(p-z[e.index(m)]+c/2)%c-c/2 for p,i in zip(z,e) if i==x]
    h=(max(dz)-min(dz))/2
    if abs(sum(dz))>.05 or not 0.6<h<3:continue
    modes=r['modes']
    w.writerow([r['jid'],m,x,int(str(r['spg_number'])=='187'),a,round(h,6),r['formation_energy_peratom'],sorted(modes)[3] if isinstance(modes,list) and len(modes)==9 else 'nan'])
