"""Independent spin-zero retry from isovalent W reference density."""
from parent_energy import *
def rec(key):
    from ase.io import read
    import gaussian as ga
    ga.level=1
    ga.lib.num_threads(3)
    dm=root/'WS2.npy'
    src=Path('results')/(key+'.cif')
    obj=ga.calc(key,100,read(src),40,spin=0,save_dm=dm if key=='WS2' else None,guess=None if key=='WS2' else dm)
    obj.update(sha256=hashlib.sha256(src.read_bytes()).hexdigest(),initial='atom' if key=='WS2' else 'WS2')
    (root/(key+'_retry.json')).write_text(json.dumps(obj,indent=2))
def runner(k):
    f=root/(k+'_retry.txt')
    with f.open('w') as log:
        subprocess.run([sys.executable,'-u','retry10.py',k],stdout=log,stderr=subprocess.STDOUT,check=True)
    f.write_text('\n'.join(l for l in f.read_text().splitlines() if l.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
if __name__=='__main__':
    if len(sys.argv)>1:rec(sys.argv[1])
    else:
        runner('WS2')
        with ThreadPoolExecutor(2) as pool:list(pool.map(runner,['MoS2','MoSe2']))
