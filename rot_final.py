from rot_symmetric import *
if __name__=='__main__':
    key='C07_2'
    for tag in 'FG':
        prev=chr(ord(tag)-1)
        x=proposal(key,prev)
        q=key+'_'+tag
        job((q,x))
        print(q,energy(q)-energy(key+'_'+prev),flush=True)
        if energy(q)>energy(key+'_'+prev)+.001:raise ValueError('uphill')
        batch(probes(key,tag)+mixed(key,tag)+reverse(key,tag))
        g,_=inspect(key,tag)
        w=np.linalg.eigvalsh(centered(key,tag))
        print(g,w,flush=True)
        if np.linalg.norm(g)<.05 and min(w)>0:break
