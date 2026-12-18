from neb_refit import *
from fine_opt import points,extra,full,diff
def peak():
    score=min(csv.DictReader(open(out/'neb2_scores.csv')),key=lambda r:float(r['MAE']))
    assert score['converged']=='True'
    r=next(r for r in csv.DictReader(open(out/'neb2_points.csv')) if r['length']==score['length'] and r['image']==score['peak_index'])
    return np.array([float(r[k]) for k in fields])
def stencil(k,x):return points(k,0,x)|extra(k,0,x)
def info(k):
    g=diff(k)[0]
    w=np.linalg.eigvalsh(full(k))
    print(k,E(k)-E(ends[0]),g,np.linalg.norm(g),w,flush=True)
    return np.linalg.norm(g)<.05 and w[0]<0<w[1]
def move(k,x):
    w,v=np.linalg.eigh(full(k))
    g=diff(k)[0]
    w[0]=-max(abs(w[0]),.75)
    d=-v@((v.T@g)/np.r_[w[0],np.maximum(w[1:],1.)])
    return np.round(x+d*min(1,.09/np.linalg.norm(d)),9)
if __name__=='__main__':
    x=peak()
    for k in ['check3TA','check3TB','check3TC']:
        dispatch(stencil(k,x))
        if info(k):break
        x=move(k,x)
