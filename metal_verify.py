"""Energy bookkeeping and joint force check. No rate or free-energy estimates."""
from metal_joint import joint,proposal,grad
from metal_report import *
def run():
    summary([routes(),hydrogen(),joint(0),joint(1)])
    rows=[]
    for i in [0,1]:
        q=f'q{i}';j=f'j{i}'
        step=proposal(i)
        g=grad(i)
        a=read(root/(j+'.cif'));b=read(root/(q+'.cif'))
        assert np.allclose(a.positions[:-1],b.positions[:-1])
        assert np.allclose(a.positions[-1]-b.positions[-1],step)
        rows.append(dict(start=['Mo','W'][i],dx_A=step[0],dy_A=step[1],dz_A=step[2],move_A=np.linalg.norm(step),change_eV=energy(j)-energy(q),F_Mo_z=-g[0],F_W_z=-g[1],H_force_eV_A=np.linalg.norm(g[2:]),joint_force_eV_A=np.linalg.norm(g)))
    save('metal_joint.csv',rows)
    compare=[]
    for stage,mo,w in [('initial','s0_11','s1_11'),('metal_z','q0','q1'),('H_step','j0','j1')]:
        compare.append(dict(stage=stage,Mo_eV=energy(mo),W_eV=energy(w),W_minus_Mo_eV=energy(w)-energy(mo)))
    save('metal_order.csv',compare)
    print(rows,compare)
if __name__=='__main__':run()
