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



from geom import patterns
import json,math
rows=[]
for N,sets,E,pats in patterns(4):
 inputrows={tuple(r['p']):r for r in json.load(open(f'prod{N}.json'))}
 assert set(inputrows)==pats
 if N==4:pats={(0,1,1,1,1,0)} # exact square-core ring class separately
 maps,ops,Id,words,current_cross=init(N)
 assert [m[2]for m in maps]=={2:[3,1],3:[7,3],4:[23,15]}[N]
 cur={i:current_cross([words(*i,a)for a in range(3)])for i in E}
 alpha=F(-383,1000)if N<=3 else F(-501,1000)
 for p in sorted(pats):
  co=inputrows[p]['coeff'];assert len(co)==len(E)+N and all(type(x)==int and 0<=x<=10000 for x in co)
  terms=[(-alpha*N,Id)]+[(F(-1,4),[op[i,i+N]for op in ops])for i in range(N)]
  for (i,j),w,k in zip(E,p,co):
   if w:terms.append((F(1,8),[op[i,j]+op[i+N,j+N]-op[i,j+N]-op[j,i+N]for op in ops]))
   if k:terms.append((F(-k,16000),cur[i,j]))
  for i,k in enumerate(co[len(E):]):
   if not k:continue
   C=[[]for _ in range(3)]
   for j in range(N):
    if i!=j and p[E.index(tuple(sorted((i,j))))]:
     for a in range(3):C[a]+=words(i,j,a)
   terms.append((F(-k,16000),current_cross(C)))
  den=math.lcm(*(z.denominator for z,_ in terms))
  for b in range(2):
   ab=sum(abs(int(den*z))*int(np.abs(v[b]).max())for z,v in terms);assert ab<2**60
   M=sum(int(den*z)*v[b]for z,v in terms);assert np.array_equal(M,M.T)
   n=len(M);ev=float(np.linalg.eigvalsh(M.astype(float))[0]);assert ev>0
   L=np.linalg.cholesky(M.astype(float)-max(.125,ev/3)*np.eye(n))
   for bits in [7,9,11,13,15,17]:
    sc=1<<bits;Q=np.rint(L*sc).astype(np.int64);mx=max(sum(int(x)**2 for x in r)for r in Q);mm=int(np.abs(M).max())*sc**2
    assert mx+mm<2**61 and n*(mx+mm)<2**63
    R=M*sc**2-Q@Q.T;mar=int(np.min(2*np.diag(R)-np.abs(R).sum(axis=1)))
    if mar>0:break
   else:raise ValueError((N,p,b,mar))
   rows.append(dict(N=N,p=p,par=b,alpha=str(alpha),bits=bits,margin=mar))
   print('strict SPD',rows[-1],flush=True)
assert len(rows)==8 and F(-1,4)>F(-383,1000)
Path('exact_rows.json').write_text(json.dumps(rows,indent=2)+'\n')
