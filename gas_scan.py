"""H2 bond scan at the same numerical settings as C01."""
import os
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
from ase.io import read
import gaussian as ga
import json
ga.lib.num_threads(2)
ga.level=1
root=Path('gas')
root.mkdir(exist_ok=True)
for d in [68,70,72,74,76,78,80,82,84]:
    a=read('adsorption/H2.cif')
    a.set_distance(0,1,d/100,fix=.5)
    dest=root/f'{d}.json'
    if not dest.exists():
        rec=ga.calc('H2',100,a,16)
        rec['bond_A']=a.get_distance(0,1)
        dest.write_text(json.dumps(rec,indent=2))
