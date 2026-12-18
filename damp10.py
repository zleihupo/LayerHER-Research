import sys,time,json,os
from pathlib import Path
from ase.io import read
from ase.units import Hartree
from pyscf import lib
from pyscf.pbc import gto,dft

lib.num_threads(4)
def calc(name,cut,atoms=None,warm=180,spin=None,guess=None,save_dm=None,pre_shift=.25):
    if atoms is None: atoms=read(('results/' if '_' not in name and name!='H2' else 'adsorption/')+name+'.cif')
    cell=gto.Cell()
    cell.a=atoms.cell.array
    cell.atom=list(zip(atoms.get_chemical_symbols(),atoms.positions))
    cell.spin=int(sum(atoms.numbers)%2) if spin is None else spin
    cell.basis='gth-szv-molopt-sr'
    cell.pseudo='gth-pbe'
    cell.ke_cutoff=cut
    cell.precision=1e-6
    cell.verbose=4
    cell.max_memory=3500
    cell.build()
    mf=(dft.UKS if cell.spin else dft.RKS)(cell)
    mf.xc='PBE'
    mf=mf.density_fit(auxbasis='weigend')
    mf.grids=dft.gen_grid.BeckeGrids(cell)
    mf.grids.level=level
    mf.conv_tol=1e-7
    mf.max_cycle=180
    mf.chkfile=None
    mf.init_guess='atom'
    mf.level_shift=pre_shift
    mf.diis_space=14
    mf.damp=.65
    mf.diis_start_cycle=10
    mf.conv_tol_grad=1e-5
    import numpy as np
    if guess is None:
        mf.max_cycle=warm
        mf.kernel()
        dm=mf.make_rdm1()
    else:
        dm=np.load(guess)
    mf.max_cycle=180
    mf.level_shift=0.0
    mf.diis_space=10
    mf.diis_start_cycle=1
    mf.damp=0
    energy=mf.kernel(dm0=dm)
    if not mf.converged: raise RuntimeError(name)
    if save_dm: np.save(save_dm,mf.make_rdm1())
    print('RESULT',name,energy*Hartree,flush=True)
    return dict(name=name,grid_level=level,cutoff_Ha=cut,energy_eV=energy*Hartree,spin=cell.spin,mesh=cell.mesh.tolist(),cycles=mf.cycles)
if __name__=='__main__':
    level=int(sys.argv[1]); cut=100
    root=Path('gdf')/str(level)
    root.mkdir(parents=True,exist_ok=True)
    for name in sys.argv[2:]:
        dest=root/(name+'.json')
        if not dest.exists():dest.write_text(json.dumps(calc(name,cut),indent=2))









