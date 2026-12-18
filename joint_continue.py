"""Continue damped quasi-Newton minimization with direct central-force validation."""
from joint5 import *
from concurrent.futures import as_completed
def path(i):
    return ['j'+str(i)]+[f'joint{i}{a}' for a in 'ABCDE']
def update(prev,q,B):
    s=xy(q)-xy(prev)
    g,d=derivatives(q)
    y=g-derivatives(prev)[0]
    z=B@s
    if y@s>1e-7 and s@z>1e-7:
        B=B+np.outer(y,y)/(s@y)-np.outer(z,z)/(s@z)
    B[np.diag_indices(5)]=d
    return B
def optimize(pool,i):
    labels=path(i)
    B=matrix(labels[0])
    for n,q in enumerate(labels[1:],1):
        prev=labels[n-1]
        x=step(prev,B)
        points=axial(i,q,x)
        if n>1:
            pool.submit(job,(q,points[q])).result()
            if energy(q)>energy(prev)+.0001:raise ValueError(q+' uphill')
            tasks=[pool.submit(job,p) for p in list(points.items())[1:]]
            for task in as_completed(tasks):task.result()
        assert np.allclose(x,xy(q))
        g,d=derivatives(q)
        B=update(prev,q,B)
        print(q,energy(q)-energy(prev),np.linalg.norm(g),np.linalg.eigvalsh(B),flush=True)
        if np.linalg.norm(g)<.05 and energy(q)<energy(labels[0]):
            tasks=[pool.submit(job,p) for p in cross(i,q).items()]
            for task in as_completed(tasks):task.result()
            print(q,'curvature',np.linalg.eigvalsh(matrix(q)),flush=True)
            break
if __name__=='__main__':
    with ThreadPoolExecutor(6) as pool,ThreadPoolExecutor(2) as groups:
        for task in as_completed([groups.submit(optimize,pool,i) for i in [0,1]]):task.result()
