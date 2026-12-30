"""Source valence DMRG. Map contracted functions by atomic overlap, no target SCF."""
import time,sys,tempfile,json
import numpy as np
import scipy.linalg as la
from pyscf import gto,scf,ao2mo
from pyblock2.driver.core import DMRGDriver, SymmetryTypes, MPOAlgorithmTypes
N=int(sys.argv[1]); R=float(sys.argv[2]); start=time.time()
def stamp(k): print(k, time.time()-start, file=sys.stderr, flush=True)
def atom(b):
    return gto.M(atom='H 0 0 0',spin=1,basis={'H':[s for s in gto.basis.load(b,'H') if s[0]==0]},verbose=0)
def invsqrt(s):
    d,u=la.eigh(s)
    assert d.min()>1e-10,d.min()
    return (u/np.sqrt(d))@u.T
src=atom('ccpvtz')
A=la.eigh(scf.hf.get_hcore(src),src.intor('int1e_ovlp'))[1][:,:2]
def molecule(b):
    a=atom(b)
    S=a.intor('int1e_ovlp')
    B=la.solve(S,gto.intor_cross('int1e_ovlp',a,src)@A)
    norms=np.sqrt((B*(S@B)).sum(0)); B/=norms
    # Expand each of the two normalized radial contractions in normalized primitives.
    parts=[]
    for k in range(a.nbas):
        c=a.bas_ctr_coeff(k)@B[a.ao_loc_nr()[k]:a.ao_loc_nr()[k+1]]
        parts.extend([[float(x),*row.tolist()] for x,row in zip(a.bas_exp(k),c)])
    basis={'H':[[0,*parts]]}
    check=gto.M(atom='H 0 0 0',spin=1,basis=basis,verbose=0)
    assert abs(gto.intor_cross('int1e_ovlp',check,a)-B.T@S).max()<1e-10
    mol=gto.M(atom=[('H',(0,0,R*i)) for i in range(N)],basis=basis,unit='Bohr',verbose=0)
    return mol,norms
m,_=molecule('ccpvtz')
mf=scf.RHF(m); mf.conv_tol=1e-10; mf.max_cycle=120
hf=mf.kernel(); assert mf.converged
stamp("rhf") 
C=mf.mo_coeff
S=mf.get_ovlp()
occ=C[:,:N//2]; vir=C[:,N//2:]
# Complete the occupied orbitals by the projected atomic 1s space.
u=la.svd(vir.T@S[:,::2],full_matrices=False)[0][:,:N//2]
active=np.column_stack([occ,vir@u])
Z=m.intor('int1e_r',comp=3)[2]
L=active@la.eigh(active.T@Z@active)[1]
tmp=tempfile.TemporaryDirectory()
drv=DMRGDriver(scratch=tmp.name,symm_type=SymmetryTypes.SU2,n_threads=1,stack_mem=310_000_000)
drv.bw.b.Random.rand_seed(431)
drv.initialize_system(n_sites=N,n_elec=N,spin=0)
def operators(m,L):
    err=abs(L.T@m.intor('int1e_ovlp')@L-np.eye(N)).max()
    assert err<1e-7,err
    h=L.T@scf.hf.get_hcore(m)@L
    stamp("one")
    ao=m.intor("int2e",aosym="s8")
    stamp("two")
    v=ao2mo.restore(1,ao2mo.incore.full(ao,L),N)
    stamp("mo")
    return drv.get_qc_mpo(h,v,algo_type=MPOAlgorithmTypes.Conventional,ecore=m.energy_nuc(),iprint=0,integral_cutoff=1e-13),float(err)
H,_=operators(m,L)
stamp("source-mpo")
psi=drv.get_random_mps(tag='H',bond_dim=24)
eng=drv.dmrg(H,psi,n_sweeps=6,bond_dims=[12,16,20,24,24,24],noises=[1e-4,1e-5,1e-6,1e-6,0,0],thrds=[1e-8]*4+[1e-10]*2,tol=0,iprint=0)
def measure(h):return drv.expectation(psi,h,psi)/N
stamp("source-dmrg")
e0=measure(H)
norm=drv.expectation(psi,drv.get_identity_mpo(),psi)
assert abs(norm-1)<1e-7 and e0<hf/N+1e-7,(norm,e0,hf/N)
for b in ['ccpvqz','ccpv5z']:
    mol,n=molecule(b)
    raw=np.tile(n,N)[:,None]*L
    M=raw@invsqrt(raw.T@mol.intor('int1e_ovlp')@raw)
    op,err=operators(mol,M)
    stamp(b)
    e=measure(op)
    del op
    replay=measure(H)
    assert abs(replay-e0)<1e-8
    print(json.dumps(dict(id=f'Hchain/chain_{N}_O_R{R:g}_{b}',source='ccpvtz',sourceEnergy=e0,hf=hf/N,orthErr=err,norm=norm,replay=replay,E=e,seconds=time.time()-start)),flush=True)
