from parent_energy import *
def run(k):
    path=root/(k+'.txt')
    with path.open('w') as f:
        p=subprocess.run([sys.executable,'-u','mos10.py',k],stdout=f,stderr=subprocess.STDOUT)
    path.write_text('\n'.join(l for l in path.read_text().splitlines() if l.startswith(('cycle=', 'Extra cycle','nelec by numeric','converged SCF','SCF not converged','RESULT')))+'\n')
    print(k,p.returncode,flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:
        import damp10 as ga
        from ase.io import read
        ga.level=1
        ga.lib.num_threads(3)
        k=sys.argv[1]
        p=Path('results/MoS2.cif')
        r=ga.calc('MoS2',100,read(p),55,spin=0,pre_shift={'damp':.25,'shift':.65}[k])
        r.update(sha256=hashlib.sha256(p.read_bytes()).hexdigest())
        (root/(k+'.json')).write_text(json.dumps(r,indent=2))
    else:
        with ThreadPoolExecutor(2) as pool:list(pool.map(run,['damp','shift']))
