"""hole density by row and nn hole pattern of a saved t-J state"""
import sys,os,json,shutil,numpy as np
from pyblock2.driver.core import DMRGDriver,SymmetryTypes
name,ordr,Lx,Ly,nh=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]); N=Lx*Ly
scr=f'/tmp/dens_{name}'; shutil.rmtree(scr,ignore_errors=True)
d=DMRGDriver(scratch=scr,symm_type=SymmetryTypes.SAnySU2,n_threads=2,stack_mem=int(2e9)); d.set_symmetry_groups('U1Fermi','SU2','SU2'); Q=d.bw.SX
d.initialize_system(n_sites=N,vacuum=Q(0,0,0),target=Q(N-nh,(N-nh)%2,(N-nh)%2),hamil_init=False)
for f in os.listdir(f'st/{name}/ck'): shutil.copy(f'st/{name}/ck/{f}',scr)
ket=d.load_mps('K',nroots=1); r2=2**.5
d.ghamil=d.get_custom_hamiltonian([[(Q(0,0,0),1),(Q(1,1,1),1)]]*N,[{"":np.eye(2),"C":np.array([[0,0],[1.,0]]),"D":np.array([[0,r2],[0,0.]])}]*N)
p=__import__('orders').path(ordr,Lx,Ly); im=d.get_identity_mpo(); nrm=d.expectation(ket,im,ket)
for y in range(Ly):
    b=d.expr_builder()
    for k,c in enumerate(p):
        if c[1]==y: b.add_term("(C+D)0",[k,k],r2)
    n=d.expectation(ket,d.get_mpo(b.finalize(adjust_order=True),algo_type=None,iprint=0),ket)/nrm
    print(y,'holes %.3f'%(Lx-n),flush=True)
shutil.rmtree(scr)
