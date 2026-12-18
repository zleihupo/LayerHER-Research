from fine5 import *
from coverage_sites import save,out
import csv
ends=['check3new','check3W']
fields=['Mo_z','W_z','Hx','Hy','Hz']
origin=state(0,0,0)
shift=np.r_[0.,0.,state(1,0,0).positions[-1]-origin.positions[-1]]
def vector(a):
    return np.r_[a.positions[[5,3],2]-origin.positions[[5,3],2],a.positions[-1]-origin.positions[-1]]
start,end=[vector(read(dest/(k+'.cif'))) for k in ends]
def task(x,i):
    return (i,x-i*shift)
def anchors():
    return {f'check3L{i}':task(start+(end-start)*i/10,int(i>5)) for i in [2,3,4,5,6,7,1,8,9]}
if __name__=='__main__':dispatch(anchors())
