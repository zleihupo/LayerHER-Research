from fit import *
def stencil(tag,pos,h=.055,full=True):
    pos=np.asarray(pos)
    tasks={tag:pos}
    for j,x in enumerate('xyz'):
        for sign,v in [('p',1),('m',-1)]:tasks[tag+x+sign]=pos+v*h*np.eye(3)[j]
    if full:
        for j,k in [(0,1),(0,2),(1,2)]:
            for sign,v in [('p',1),('m',-1)]:
                tasks[tag+'xyz'[j]+'xyz'[k]+sign]=pos+v*h*(np.eye(3)[j]+np.eye(3)[k])
    return tasks
def derivatives(tag,h=.055):
    x,e=data(tag)
    val=lambda k:data(tag+k)[1]-e
    g=np.array([(val(k+'p')-val(k+'m'))/(2*h) for k in 'xyz'])
    K=np.diag([(val(k+'p')+val(k+'m'))/h**2 for k in 'xyz'])
    for i,j in [(0,1),(0,2),(1,2)]:
        k='xyz'[i]+'xyz'[j]
        K[i,j]=K[j,i]=((val(k+'p')+val(k+'m'))/h**2-K[i,i]-K[j,j])/2
    return g,K
