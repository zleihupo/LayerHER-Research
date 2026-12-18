from soft_test import *
def line():
    return {f'softp{d}':args(0,xy(q)+d*.01*mode()) for d in [12,16,20,24,30,40]}
if __name__=='__main__':
    batch(line())
    for k in line():print(k,energy(k)-energy(q))
