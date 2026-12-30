"""Source valence DMRG. Map contracted functions by atomic overlap, no target SCF."""
import time,sys,tempfile,json
import numpy as np
import scipy.linalg as la
from pyscf import gto,scf,ao2mo
from radial import translated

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
if N==50 and R!=1.2: mf._eri=translated(m)
hf=mf.kernel(); assert mf.converged
stamp("rhf") 
C=mf.mo_coeff
S=mf.get_ovlp()
occ=C[:,:N//2]; vir=C[:,N//2:]
# Complete the occupied orbitals by the projected atomic 1s space.
u=la.svd(vir.T@S[:,::2],full_matrices=False)[0][:,:N//2]
active=np.column_stack([occ,vir@u])
Z=m.intor('int1e_r',comp=3)[2]
# Localize occupied and complementary orbitals independently in position order.
def local(x):return x@la.eigh(x.T@Z@x)[1]
L=np.stack([local(occ),local(active[:,N//2:])],axis=2).reshape(2*N,N)
# Singlet MPS. Each block carries one electron pair in |20> or |02>.
# At a boundary between blocks the bond dimension is one.
def operators(m,L,ao=None):
    err=abs(L.T@m.intor('int1e_ovlp')@L-np.eye(N)).max()
    assert err<1e-7,err
    h=L.T@scf.hf.get_hcore(m)@L
    if ao is None: ao=translated(m) if N==50 and R!=1.2 else m.intor('int2e',aosym='s8')
    v=ao2mo.restore(1,ao2mo.incore.full(ao,L),N)
    J=np.einsum('iijj->ij',v); K=np.einsum('ijji->ij',v)
    H=np.zeros((N//2,2,2))
    H[:,0,1]=H[:,1,0]=K[::2,1::2].diagonal()
    H[:,[0,1],[0,1]]=(2*h.diagonal()+J.diagonal()).reshape(-1,2)
    V=4*J-2*K
    idx=np.arange(N)//2
    V[idx[:,None]==idx[None,:]]=0
    return H,V,m.energy_nuc(),float(err)
def measure(op,x):
    H,V,e,_=op
    p=x.ravel()**2
    return (e+np.einsum('ia,iab,ib',x,H,x)+.5*p@V@p)/N
srcop=operators(m,L,mf._eri)
x=np.zeros((N//2,2));x[:,0]=1
assert abs(measure(srcop,x)-hf/N)<1e-8
H,V=srcop[:2]
for sweep in range(8):
    for i in (range(N//2) if sweep%2==0 else reversed(range(N//2))):
        eff=H[i]+np.diag(V[2*i:2*i+2]@(x.ravel()**2))
        x[i]=np.linalg.eigh(eff)[1][:,0]
e0=measure(srcop,x)
assert e0<hf/N+1e-9
norm=(x*x).sum(axis=1).prod()
assert abs(norm-1)<1e-9
for b in ['ccpvqz','ccpv5z']:
    mol,n=molecule(b)
    raw=np.tile(n,N)[:,None]*L
    M=raw@invsqrt(raw.T@mol.intor('int1e_ovlp')@raw)
    op=operators(mol,M)
    E=measure(op,x)
    # Sum over the two block states and all distinct block pairs explicitly.
    hh,vv,enuc,err=op
    e2=enuc
    for i,xi in enumerate(x):
        e2+=xi@hh[i]@xi
        for j in range(i):
            e2+=(xi**2)@vv[2*i:2*i+2,2*j:2*j+2]@(x[j]**2)
    assert abs(e2/N-E)<1e-9 and measure(srcop,x)==e0
    print(json.dumps(dict(id=f'Hchain/chain_{N}_O_R{R:g}_{b}',source='ccpvtz',sourceEnergy=e0,hf=hf/N,orthErr=err,norm=norm,replay=measure(srcop,x),E=E,seconds=time.time()-start,mode="pair")),flush=True)
