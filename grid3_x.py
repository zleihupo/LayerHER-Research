"""Level-3 control for the H-x force, selected after comparing grids 1 and 2."""
from fine5 import *
def launch(name):
    key='g3_'+name
    if (dest/(key+'.json')).exists():return
    log=dest/(key+'.txt')
    with log.open('w') as f:
        subprocess.run([sys.executable,'-u','grid3_x.py',name],stdout=f,stderr=subprocess.STDOUT,check=True)
    log.write_text('\n'.join(l for l in log.read_text().splitlines() if l.startswith(('cycle=','Extra cycle','nelec by numeric','converged SCF','RESULT')))+'\n')
    print(key,flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:
        import gaussian as ga
        ga.level=3;ga.lib.num_threads(2)
        name=sys.argv[1]
        i=labels.index(name[:7])
        a=read(root/(name+'.cif'))
        key='g3_'+name
        r=ga.calc(key,100,a,spin=1,guess=f'rotopt/C07_{i+1}_x.npy')
        (dest/(key+'.json')).write_text(json.dumps(r,indent=2))
    else:
        with ThreadPoolExecutor(2) as pool:list(pool.map(launch,[k+s for k in labels for s in ('xm','xp','')]))
