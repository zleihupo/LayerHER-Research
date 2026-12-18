"""Five-coordinate force check for all images of the sampled C07 connection."""
from neb_base import *
from fine_report import audit
rows=list(csv.DictReader(open(out/'neb_connection.csv')))
positions=np.array([vector(read(dest/(r['key']+'.cif'))) for r in rows])
order=[12,2,11,3,13,1,10,4,9,5,8,6]
def jobs(n):
    k=rows[n]['key']
    i=json.loads(record(k).with_suffix('.json').read_text())['side']
    p=points(k,i,positions[n]-i*shift)
    del p[k]
    return p
def evaluate(n):
    k=rows[n]['key']
    force=-diff(k)[0]
    tangent=np.zeros(5)
    if n not in (0,7,14):
        tangent=positions[n+1]-positions[n] if n<7 else positions[n]-positions[n-1]
        tangent/=np.linalg.norm(tangent)
    perp=force-force@tangent*tangent
    return dict(frame=n+1,key=k,**dict(zip(['F_Mo_z','F_W_z','F_Hx','F_Hy','F_Hz'],force)),norm=np.linalg.norm(force),parallel=force@tangent if tangent.any() else None,normal=np.linalg.norm(perp) if tangent.any() else None,criterion=np.linalg.norm(perp),passed=bool(np.linalg.norm(perp)<.05))
def report():
    scores=[];raw=[]
    for n in range(15):
        if all(record(k).with_suffix('.json').exists() for k in jobs(n)):
            raw.extend(audit(k,*v) for k,v in jobs(n).items())
            scores.append(evaluate(n))
    save('path_forces.csv',scores)
    save('path_force_audit.csv',raw)
    print([(r['frame'],round(r['criterion'],4)) for r in scores],flush=True)
if __name__=='__main__':
    for i in range(0,len(order),3):
        dispatch(combine([jobs(n) for n in order[i:i+3]]))
        report()
