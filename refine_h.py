from stencil import *
if __name__=='__main__':
    tasks=stencil('A',[.194,-.092,.066])
    batch(tasks)
    g,K=derivatives('A')
    print(g,K,np.linalg.eigvalsh(K),data('A')[0]-np.linalg.solve(K,g))
