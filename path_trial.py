"""Small transverse displacements from frame 13; do not replace the sampled path."""
from path_forces import *
def transverse():
    n=12
    k=rows[n]['key']
    tangent=positions[n]-positions[n-1]
    tangent/=np.linalg.norm(tangent)
    force=-diff(k)[0]
    v=force-tangent*(tangent@force)
    v/=np.linalg.norm(v)
    assert abs(tangent@v)<1e-10
    return {f'check3probe{s}':task(positions[n]+v*(s/100),1) for s in [-3,3,6,9]}
def verify():
    d=transverse()
    tests=[]
    for k,args in d.items():
        rec=audit(k,*args)
        rec.update(step_A=int(k.split('probe')[1])/100,delta_meV=1000*(E(k)-E(rows[12]['key'])))
        tests.append(rec)
    save('path_trial.csv',tests)
    print([r['delta_meV'] for r in tests])
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:list(pool.map(work,transverse().items()))
    verify()
