from sample9 import *
from stencil import stencil
import csv
codes=('C03','C07')
def record(key):
    obj=json.loads((root/(key+'.json')).read_text())
    return np.array(obj['offset_A']),obj['energy_eV']
def first(code):
    # Reuse the prior axial probes, including the forward x stencil for C03.
    refs=list(csv.DictReader(open('results/probe_points.csv')))
    old={r['direction']+str(round(100*float(r['step_A']))):float(r['shift_eV']) for r in refs if r['id']==code}
    e0=json.loads(Path(f'screen/{code}_H.json').read_text())['energy_eV']
    K=np.zeros((3,3));g=np.zeros(3)
    for i,k in enumerate('xyz'):
        p=old[k+'p8']
        if k+'m8' in old:
            m=old[k+'m8']
            g[i]=(p-m)/.16
            K[i,i]=(p+m)/.08**2
        else:
            q=old[k+'p4']
            g[i]=(4*q-p)/.08
            K[i,i]=(p-2*q)/.04**2
    for i,j in [(0,1),(0,2),(1,2)]:
        key=code+'_'+'xyz'[i]+'xyz'[j]
        v,e=record(key)
        sum_single=sum(old['xyz'[l]+('p8' if v[l]>0 else 'm8')] for l in [i,j])
        K[i,j]=K[j,i]=(e-e0-sum_single)/(v[i]*v[j])
    return g,K
def step(g,K,radius):
    d,U=np.linalg.eigh(K)
    p=-U@((U.T@g)/np.maximum(d,.6))
    return p*min(1.,radius/np.linalg.norm(p))
def force(tag,h):
    return np.array([(record(tag+k+'m')[1]-record(tag+k+'p')[1])/(2*h) for k in 'xyz'])
def hessian(tag,h):
    e=record(tag)[1]
    def diff(k):return ((record(tag+k+'p')[1]-e)+(record(tag+k+'m')[1]-e))/h**2
    K=np.diag([diff(k) for k in 'xyz'])
    for i,j in [(0,1),(0,2),(1,2)]:
        K[i,j]=K[j,i]=(diff('xyz'[i]+'xyz'[j])-K[i,i]-K[j,j])/2
    return K
def plan(code,tag):
    if tag=='A':return np.round(step(*first(code),.10),6)
    prev=code+'_'+chr(ord(tag)-1)
    x,e=record(prev)
    h=sizes[prev[-1]]
    return np.round(x+step(-force(prev,h),hessian(prev,h),.08),6)
sizes={'A':.035,'B':.025,'C':.02}
if __name__=='__main__':
    tag=sys.argv[1]
    chosen=sys.argv[2:] or codes
    orders={}
    for code in chosen:
        pos=plan(code,tag)
        print(code,pos,flush=True)
        orders[code]=list(stencil(code+'_'+tag,pos,sizes[tag]).items())
    batch(dict(item for pairs in zip(*orders.values()) for item in pairs))
    for code in chosen:
        name=code+'_'+tag
        f=force(name,sizes[tag])
        print(name,f,np.linalg.norm(f),np.linalg.eigvalsh(hessian(name,sizes[tag])))
