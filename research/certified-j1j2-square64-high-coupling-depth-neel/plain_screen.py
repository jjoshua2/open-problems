from itertools import combinations,permutations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
import numpy as np, scipy.optimize as so
from pathlib import Path
def init(N):
    # Independent orbit action and operator compression via bit permutation and Pauli words, without dense full operators.
    nstate=np.array([i for i in range(1<<(2*N))if i.bit_count()==N],dtype=np.int32)
    def sw(x):return ((x&((1<<N)-1))<<N)|(x>>N)
    maps=[]
    for par in [1,-1]:
     col=np.full(1<<(2*N),-1,dtype=np.int64);sign=np.zeros(1<<(2*N),dtype=np.int64);seen=set();n=0
     for x in nstate:
      x=int(x)
      if x in seen:continue
      orbit=[(x,1),(sw(x),1),(x^((1<<(2*N))-1),par),(sw(x)^((1<<(2*N))-1),par)]
      seen.update(y for y,s in orbit)
      good={}
      for y,s in orbit:
       if y in good and good[y]!=s:break
       good[y]=s
      else:
       for y,s in good.items():col[y]=n;sign[y]=s
       n+=1
     assert n>0
     maps.append((col,sign,n))
    print('independent copy-symmetric flip dimensions',[m[2]for m in maps],flush=True)
    def compress(dest,coeff,map_):
     col,sign,n=map_;s=nstate;ok=(col[dest]>=0)&(col[s]>=0)
     out=np.zeros((n,n),dtype=np.int64)
     np.add.at(out,(col[dest[ok]],col[s[ok]]),sign[dest[ok]]*sign[s[ok]]*coeff[ok])
     return out
    def PauliDot(i,j,m):
     s=nstate;f=((s>>i)^(s>>j))&1;dest=s^(f*((1<<i)|(1<<j)))
     # 4 S_i·S_j=2P−I; diagonal equal spin 1, unequal -1 and offdiag +2.
     return compress(s,1-2*f,m)+compress(dest,2*f,m)
    ops=[{(i,j):PauliDot(i,j,m)for i,j in combinations(range(2*N),2)}for m in maps]
    Id=[compress(nstate,np.ones(len(nstate),dtype=np.int64),m)for m in maps]
    for group in ops:
     for M in group.values():assert np.array_equal(M,M.T)
    # 4 O_{ij}^a = −Σ_{bc} ε_{abc} σ_i^b σ_j^c
    def eps(a,b,c):
     if len({a,b,c})<3:return 0
     return 1 if (a,b,c) in [(0,1,2),(1,2,0),(2,0,1)] else -1
    def words(i,j,a):
     return [( -eps(a,b,c),((i,b),(j,c)))for b,c in product(range(3),repeat=2)if eps(a,b,c)]
    def powerword(w):
     s=nstate;dest=s.copy();phase=np.ones(len(s),np.int64);imag=0
     # Distinct-site product. Y has i*(2 bit−1), Z 2bit−1, X flip.
     for i,a in w:
      if a==1:phase*=2*((s>>i)&1)-1;imag+=1;dest^=1<<i
      elif a==0:dest^=1<<i
      elif a==2:phase*=2*((s>>i)&1)-1
      else:assert False
     assert imag%2==0 # each vector dot term separately either real or two imaginary factors.
     return dest,phase*((-1)**(imag//2))
    def current_cross(terms):
     # terms[a] is list of exact Pauli strings of 4O_i^a or 40 O_H^a.
     mats=[np.zeros_like(M)for M in Id]
     for a in range(3):
      for (x,u),(y,v)in product(terms[a],repeat=2):
       dst,coeff=powerword(u+tuple((i+N,b)for i,b in v))
       for k,m in enumerate(maps):mats[k]+=compress(dst,x*y*coeff,m)
     assert all(np.array_equal(M,M.T)for M in mats)
     return mats
    return maps,ops,Id,words,current_cross

first={(1,0),(-1,0),(0,1),(0,-1)}
second={(1,1),(-1,-1),(1,-1),(-1,1)}
def adj(p,q):
 d=(q[0]-p[0],q[1]-p[1]);return 1 if d in first else 2 if d in second else 0
def normalize(S):return tuple(sorted((a-min(x for x,y in S),b-min(y for x,y in S))for a,b in S))
sets={((0,0),)}
for N in range(2,7):
 sets={normalize(set(S)|{(x+dx,y+dy)}) for S in sets for x,y in S for dx,dy in first|second if (x+dx,y+dy) not in S}
 E=list(combinations(range(N),2));pats=set()
 for S in sets:
  m=[[adj(p,q)for q in S]for p in S];color=[(r.count(1),r.count(2))for r in m];bins=[[i for i in range(N)if color[i]==c]for c in sorted(set(color))]
  pats.add(min(tuple(m[p[i]][p[j]]for i,j in E)for v in product(*(permutations(b)for b in bins))for p in [sum(v,())]))
 print('classes',N,len(sets),len(pats),flush=True)
 if N<2:continue
 maps,ops,Id,words,current_cross=init(N)
 I=[R.astype(float)for R in Id];D=[np.diag(1/np.sqrt(np.diag(R)))for R in I]


 from scipy.linalg import eigh
 for J in [F(4,5),F(9,10),F(1)]:
  wst=1.;worst=[]
  for p in sorted(pats):
   c=float(2*max(J,1-J));Q=[-c/4*sum(op[i,i+N]for i in range(N))for op in ops]
   for (i,j),w in zip(E,p):
    if w:
     for k,op in enumerate(ops):Q[k]+=float(1 if w==1 else J)*(op[i,j]+op[i+N,j+N]-op[i,j+N]-op[j,i+N])/8
   QQ=[d@q@d for d,q in zip(D,Q)]
   v0=min(eigh(q,subset_by_index=[0,0],eigvals_only=True)[0]for q in QQ)/N
   worst.append((v0,p))
  print('PLAIN',N,J,sorted(worst)[:3],flush=True)
