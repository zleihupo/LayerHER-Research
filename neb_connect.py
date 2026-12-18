"""Additional sampled connections; no claim to integrate steepest descent."""
from neb_mode import *
def connections():
    key='check3TC'
    x=vector(read(dest/(key+'.cif')))
    d,u=downhill(key,x)
    return {f'check3C{i}_{n}':task((1-n/4)*(x+sign*.12*u)+(n/4)*last,i)
        for i,(last,sign) in enumerate([(start,-1),(end,1)]) for n in (1,2,3)}
if __name__=='__main__':dispatch(connections())
