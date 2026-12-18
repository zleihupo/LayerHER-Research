from relax import *
def data(k):
    if k=='start':return np.zeros(3),json.loads(Path('localH/tow.json').read_text())['energy_eV']
    obj=json.loads((root/(k+'.json')).read_text())
    return np.array(obj['shift']),obj['energy_eV']
def fit(names,at):
    X=[];y=[]
    for k in names:
        pos,e=data(k)
        a,b,c=pos-at
        X.append([1,a,b,c,a*a/2,b*b/2,c*c/2,a*b,a*c,b*c])
        y.append(e-data('start')[1])
    p,_,rank,_=np.linalg.lstsq(X,y,rcond=None)
    assert rank==10
    K=np.diag(p[4:7])
    K[np.triu_indices(3,1)]=p[7:]
    K+=np.triu(K,1).T
    g=p[1:4]
    return g,K
initial='start xp xm yp ym zp zm xy xz yz'.split()
if __name__=='__main__':
    g,K=fit(initial,np.zeros(3))
    print(g,K,np.linalg.eigvalsh(K),-np.linalg.solve(K,g))
