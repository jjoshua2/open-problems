"""Electron density of a saved state by lattice site. usage: dens.py INSTANCE CK ORDER.npy"""
import sys, json, os, shutil, tempfile, numpy as np
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
I=json.load(open(sys.argv[1])); N=I['n_sites']; nel=I['params']['N_up']+I['params']['N_dn']; o=np.load(sys.argv[3]); t=tempfile.mkdtemp(dir='.',prefix='de_'); [shutil.copy(f'{sys.argv[2]}/{f}',t) for f in os.listdir(sys.argv[2])]
d=DMRGDriver(scratch=t,symm_type=SymmetryTypes.SAnySU2,n_threads=2,stack_mem=3<<30); d.set_symmetry_groups('U1Fermi','SU2','SU2'); Q=d.bw.SX; d.initialize_system(n_sites=N,vacuum=Q(0,0,0),target=Q(nel,0,0),hamil_init=False)
r2=2**.5; d.ghamil=d.get_custom_hamiltonian([[(Q(0,0,0),1),(Q(1,1,1),1)]]*N,[{'':np.eye(2),'C':np.array([[0,0],[1.,0]]),'D':np.array([[0,r2],[0,0.]])}]*N)
k=d.load_mps('K',nroots=1); r=np.zeros(N)
for p in range(N):
    b=d.expr_builder(); b.add_term('(C+D)0',[p,p],r2); r[o[p]]=d.expectation(k,d.get_mpo(b.finalize(adjust_order=True),algo_type=None,iprint=0),k)
shutil.rmtree(t); W,L=[int(v) for v in I['lattice'].replace('rectangular-','').split('x')]; print('holes per site x100'); print(np.round(100*(1-r.reshape(W,L))).astype(int)); print('sum',N-r.sum(),'by column',np.round((1-r.reshape(W,L)).sum(0),2),'by row',np.round((1-r.reshape(W,L)).sum(1),2))
