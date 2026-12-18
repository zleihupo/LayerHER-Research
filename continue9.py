"""Continue stationary-point checks, keeping failed SCFs out of reports."""
from optimize9 import *
def current(code,stage):
    name=code+'_'+stage
    h=sizes[stage]
    f=force(name,h)
    K=hessian(name,h)
    print(name, 'residual',np.linalg.norm(f),'curvature',np.linalg.eigvalsh(K),flush=True)
    return np.linalg.norm(f)<.05 and np.min(np.linalg.eigvalsh(K))>0
if __name__=='__main__':
    for stage,prev in [('B','A'),('C','B')]:
        tasks=[]
        for code in codes:
            if not (root/(code+'_'+prev+'.json')).exists():continue
            if not current(code,prev):
                x=plan(code,stage)
                print(code,stage,x,flush=True)
                tasks.append(list(stencil(code+'_'+stage,x,sizes[stage]).items()))
        if tasks:batch(dict(t for row in zip(*tasks) for t in row))
    for code in codes:
        for stage in reversed(list(sizes)):
            if (root/(code+'_'+stage+'.json')).exists():
                current(code,stage)
                break
