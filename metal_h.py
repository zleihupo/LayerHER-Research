from metal_fit import *
def hydrogen():
    points={}
    q=follow()
    for i in [0,1]:
        for a,axis in zip('xyz',np.eye(3)):
            for s,sign in [('p',1),('m',-1)]:
                points[f'h{i}{a}{s}']=(*q['q'+str(i)],*(.02*sign*axis))
    return points
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(job,hydrogen().items()))
