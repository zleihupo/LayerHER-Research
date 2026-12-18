"""Grid sensitivity at identical coordinates, no geometry transfer between grids."""
from soft_test import *
import gaussian as ga
def run(key):
    log=root/('fine_'+key+'.txt')
    if not (root/('fine_'+key+'.json')).exists():
        with log.open('w') as f:
            subprocess.run([sys.executable,'-u','joint_grid.py',key],stdout=f,stderr=subprocess.STDOUT,check=True)
        log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(key,flush=True)
fine_keys=[q,'softp4','softm4','softp8','escapeA','softp12']
if __name__=='__main__':
    if len(sys.argv)>1:
        key=sys.argv[1]
        ga.level=2
        ga.lib.num_threads(3)
        a=read(root/(key+'.cif'))
        r=ga.calc('fine_'+key,100,a,spin=1,guess='rotopt/C07_1_x.npy')
        (root/('fine_'+key+'.json')).write_text(json.dumps(r,indent=2))
    else:
        with ThreadPoolExecutor(2) as pool:list(pool.map(run,fine_keys))
