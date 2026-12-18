from pathlib import Path
import hashlib
import sys
paths=[Path('results/C01.cif'),Path('adsorption/C01_S2.cif'),Path('adsorption/H2.cif')]
def digest():
    return ''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.as_posix()+'\n' for p in paths)
if __name__=='__main__':
    if '--record' in sys.argv:
        with open('gdf/inputs.sha256','x') as out: out.write(digest())
    elif digest()!=Path('gdf/inputs.sha256').read_text():
        raise ValueError('DFT inputs changed. Recalculate before comparing.')
