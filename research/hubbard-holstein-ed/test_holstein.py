"""Independent dense and sparse full projected Hamiltonian checks."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["OMP_NUM_THREADS"]="1"
import ctypes as c,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sla
from itertools import combinations
from pathlib import Path
from math import sqrt
lib=c.CDLL(str(Path(__file__).parent/'holstein.so'))
D=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');I=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
lib.init.argtypes=[c.c_int,c.c_int,c.c_int];lib.init.restype=c.c_int;lib.nphon.restype=c.c_int;lib.phonon_codes.argtypes=[I]
lib.apply.argtypes=[D,D,c.c_double,c.c_double,c.c_double]
def brute(L,nf,caps,U,w,g,shifted):
    states=sorted(sum(1<<k for k in v) for v in combinations(range(L),nf));ns=len(states);idx={v:i for i,v in enumerate(states)}
    ix={p:i for i,p in enumerate(caps)};npn=len(caps);n=ns*ns*npn
    rr=[];cc=[];vv=[]
    for i,u in enumerate(states):
     for j,d in enumerate(states):
      for k,p in enumerate(caps):
       site=(i*ns+j)*npn+k
       rr.append(site);cc.append(site);vv.append(U*(u&d).bit_count()+w*sum(p)+(L-4*nf)*g*g/w if shifted else U*(u&d).bit_count()+w*sum(p))
       for a in range(L):
        # all spin hops via independent fermion creation-annihilation signs.
        for spin,b in enumerate((u,d)):
         for dest in (a-1,a+1):
          if not 0<=dest<L or not (b>>a&1) or (b>>dest&1):continue
          after=b^(1<<a)
          sign=(-1)**((b&((1<<a)-1)).bit_count()+(after&((1<<dest)-1)).bit_count())
          target=idx[after^(1<<dest)]
          pair=target*ns+j if spin==0 else i*ns+target
          rr.append(pair*npn+k);cc.append(site);vv.append(-sign)
        nq=((u>>a)&1)+((d>>a)&1)-(1 if shifted else 0)
        for delta in (-1,1):
         q=list(p);q[a]+=delta;q=tuple(q)
         if q not in ix:continue
         rr.append((i*ns+j)*npn+ix[q]);cc.append(site);vv.append(g*nq*sqrt(p[a]+(delta==1)))
    return sp.coo_matrix((vv,(rr,cc)),shape=(n,n)).tocsr()
def codes_for(L,nf,m):
 n=lib.init(L,nf,m);npn=lib.nphon();codes=np.zeros(npn,dtype=np.int32);lib.phonon_codes(codes)
 return n,[tuple((int(q)>>(4*i))&15 for i in range(L)) for q in codes]
for L,nf,m in [(2,1,2),(3,1,3),(4,2,2)]:
 n,caps=codes_for(L,nf,m);U=1.7;w=.7;g=.4
 h=brute(L,nf,caps,U,w,g,True)
 assert len(caps)==len(set(caps)) and all(sum(p)<=m for p in caps)
 assert abs(h-h.T).max()<=1e-14
 rng=np.random.default_rng(17)
 v=rng.normal(size=n);v/=np.linalg.norm(v)
 out=np.empty_like(v);lib.apply(v,out,U,w,g)
 err=np.linalg.norm(out-h@v)
 print('matrix check',L,nf,m,n,err)
 assert err<1e-12
# unshifted and uniformly shifted truncated descriptions converge to same physical value.
L=2;nf=1;U=2.;w=1.;g=.2;m=12
n,caps=codes_for(L,nf,m)
h=brute(L,nf,caps,U,w,g,True);h0=brute(L,nf,caps,U,w,g,False)
e=sla.eigsh(h,k=1,which='SA',tol=1e-12,return_eigenvectors=False)[0]
e0=sla.eigsh(h0,k=1,which='SA',tol=1e-12,return_eigenvectors=False)[0]
print('shift comparison',e,e0,e-e0)
assert abs(e-e0)<1e-9
