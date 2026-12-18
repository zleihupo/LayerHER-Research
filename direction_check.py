"""Recheck convergence against a longer, shifted warm start."""
import directions as d
import sys,subprocess,json
from concurrent.futures import ThreadPoolExecutor
def repeat(key):
    p=d.root/(key+'_repeat')
    if p.with_suffix('.json').exists():return
    log=p.with_suffix('.txt')
    with log.open('w') as f:
        subprocess.run([sys.executable,'-u','direction_check.py',key],stdout=f,stderr=subprocess.STDOUT,check=True)
    log.write_text('\n'.join(s for s in log.read_text().splitlines() if s.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
if __name__=='__main__':
    if len(sys.argv)>1:
        import gaussian as ga
        ga.level=1
        ga.lib.num_threads(3)
        key=sys.argv[1]
        code,k=key.split('_')
        res=ga.calc(key+'_repeat',100,d.geometry(code,int(k)),48,spin=1,pre_shift=.4)
        (d.root/(key+'_repeat.json')).write_text(json.dumps(res,indent=2))
    else:
        with ThreadPoolExecutor(4) as pool:list(pool.map(repeat,['C07_1','C07_2','C03_1','C07_0']))
