"""Independent full-Fock action test against translation reduction."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, ctypes as c
from pathlib import Path
from itertools import combinations
from scipy.sparse import coo_matrix
lib=c.CDLL(str(Path(__file__).parent/'ed_momentum.so'))
D=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.init.argtypes=[c.c_int];lib.init.restype=c.c_int
lib.project.argtypes=[D,D];lib.apply.argtypes=[D,D,c.c_double]
for nf in [1,2,3,4]:
 n=lib.init(nf)
 bits=sorted(sum(1<<i for i in ids) for ids in combinations(range(16),nf))
 m=len(bits);ix={b:i for i,b in enumerate(bits)}
 def shift(b,dx,dy):
    modes=[i for i in range(16) if b>>i&1]
    coords=[((i//4+dx)%4)*4+(i%4+dy)%4 for i in modes]
    swaps=sum(a>b for j,a in enumerate(coords) for b in coords[j+1:])
    twists=sum(i%4+dy>=4 for i in modes)
    return sum(1<<i for i in coords),(-1)**(swaps+twists)
 tt=[];ss=[]
 for dx in range(4):
    for dy in range(4):
      a,b=zip(*(shift(x,dx,dy) for x in bits))
      tt.append(np.array([ix[x] for x in a]));ss.append(np.array(b))
 tt=np.array(tt);ss=np.array(ss)
 # Build reduced-to-full lift independently. choose smallest index in each up orbit.
 rep=np.min(tt,axis=0)
 roots=sorted(set(rep));mrep=len(roots); assert mrep*m==n
 rid={i:r for r,i in enumerate(roots)}
 sizes=np.array([sum(rep==r) for r in roots])
 def lift(v):
    w=v.reshape(mrep,m)
    full=np.empty((m,m))
    for i in range(m):
      r=rid[rep[i]]
      g=np.where(tt[:,i]==rep[i])[0][0]
      full[i,:]=ss[g,i]*ss[g,:]*w[r,tt[g,:]]/np.sqrt(sizes[r])
    return full
 rng=np.random.default_rng(100+nf);v0=rng.normal(size=n);v=np.empty_like(v0);lib.project(v0,v);v/=np.linalg.norm(v)
 # Direct one-spin hopping matrix from creation/annihilation on Fock bitstrings.
 row=[];col=[];val=[]
 for x in range(4):
   for y in range(4):
    p=4*x+y
    for q,sign in [(4*((x+1)%4)+y,1),(4*x+(y+1)%4,(-1 if y==3 else 1))]:
      for i,j in [(p,q),(q,p)]:
       for k,b in enumerate(bits):
        if b>>i&1 or not (b>>j&1):continue
        f=b^(1<<j)
        s=(-1)**((b&((1<<j)-1)).bit_count()+(f&((1<<i)-1)).bit_count())
        row.append(ix[f^(1<<i)]);col.append(k);val.append(-s*sign)
 h=coo_matrix((val,(row,col)),shape=(m,m)).tocsr()
 U=5.25
 hv=np.empty_like(v);lib.apply(v,hv,U)
 fv=lift(v)
 assert abs(np.linalg.norm(fv)-1)<1e-10
 pc=np.array([i.bit_count() for i in range(1<<16)])
 pop=pc[np.bitwise_and.outer(bits,bits)]
 fh=h@fv+(h@fv.T).T+U*pop*fv
 delta=np.linalg.norm(fh-lift(hv))
 print('nf',nf,'full dimension',m*m,'reduced',n,'full action difference',delta,flush=True)
 assert delta<1e-9
