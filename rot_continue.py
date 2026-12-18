"""Run dependent finite differences. Skip cached points after coordinate checks."""
from rotcurve import *
from concurrent.futures import as_completed
import time
def solve(key,pool):
    for stage in 'ABCD':
        if stage=='A':
            needed=probes(key,stage)+mixed(key,stage)
            batch(needed)
        g,d=inspect(key,stage)
        w=np.linalg.eigvalsh(curvature(key,stage))
        print(key,stage,np.linalg.norm(g),w,flush=True)
        if np.linalg.norm(g)<.05 and min(w)>0:break
        if stage=='D':break
        tag=chr(ord(stage)+1)
        x=proposal(key,stage)
        pool.submit(job,(key+'_'+tag,x)).result()
        if energy(key+'_'+tag)>energy(key+'_'+stage)+.001:raise RuntimeError(key+' uphill')
        jobs=[pool.submit(job,p) for p in probes(key,tag)+mixed(key,tag)]
        for j in as_completed(jobs):j.result()
if __name__=='__main__':
    with ThreadPoolExecutor(6) as pool,ThreadPoolExecutor(4) as groups:
        for task in as_completed([groups.submit(solve,k,pool) for k in keys]):task.result()

