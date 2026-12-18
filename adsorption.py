"""Prepare basal-plane top sites or process completed electronic energies (eV)."""
from ase.io import read,write
from ase import Atom,Atoms
from pathlib import Path
import csv,sys,math
root=Path('adsorption')
root.mkdir(exist_ok=True)
fields=['site','E_slab_H','E_slab','E_H2','delta_ZPE','T_delta_S']
def evaluate(row):
    a,b,c,d,e=[float(row[k]) for k in fields[1:]]
    if not all(map(math.isfinite,[a,b,c,d,e])):raise ValueError('Nonfinite input')
    de=a-b-c/2
    return de,de+d-e
if __name__=='__main__':
    if len(sys.argv)==1:
        sites=[]
        for path in sorted(Path('results').glob('C??.cif')):
            slab=read(path)
            top=max(slab.positions[:,2])
            for atom in slab:
                if atom.z<top-.1:continue
                assert atom.symbol in ['S','Se']
                name=f'{path.stem}_{atom.symbol}{atom.index+1}'
                sites.append(name)
                ads=slab.copy()
                ads.info.pop('occupancy',None)
                ads.append(Atom('H',atom.position+[0,0,1.4 if atom.symbol=='S' else 1.5]))
                dest=root/(name+'.cif')
                write(dest,ads)
                check=read(dest)
                assert len(check)==13 and min(check.get_distances(12,range(12),mic=True))>1.25
        assert len(set(sites))==48
        h2=Atoms('H2',positions=[[0,0,0],[0,0,.74]],cell=[18]*3,pbc=True)
        h2.center()
        write(root/'H2.cif',h2)
        with open(root/'template.csv','w',newline='') as f:
            wr=csv.writer(f)
            wr.writerow(fields)
            wr.writerows([[name]+['']*5 for name in sites])
    else:
        with open(root/'template.csv') as f:valid={r['site'] for r in csv.DictReader(f)}
        data={}
        with open(sys.argv[1],encoding='utf-8-sig') as f:
            for row in csv.DictReader(f):
                k=row['site']
                if k not in valid or k in data:raise ValueError(k)
                if any(row[v].strip() for v in fields[1:]):data[k]=evaluate(row)
        if not data:raise ValueError('No completed energy rows')
        with open(root/'free_energy.csv','x',newline='') as f:
            wr=csv.writer(f)
            wr.writerow(['site','delta_E_eV','delta_G_eV'])
            for k in sorted(data,key=lambda k:abs(data[k][1])):wr.writerow([k,*data[k]])

