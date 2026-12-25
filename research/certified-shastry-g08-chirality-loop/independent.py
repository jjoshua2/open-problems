import numpy as np,itertools as it
from collections import Counter
from fractions import Fraction as F
from math import lcm
from scipy.sparse import csr_matrix,eye
from scipy.linalg import cholesky
from flint import fmpz_mat
import json
def geom():
 for L in (6,8,10,12,24):
  # all literal nearest bonds via directed +x/+y and dimers oriented by parity
  sites=set(it.product(range(L),repeat=2));occ={p for p in sites if sum(p)%2==0}
  def add(p,q):return tuple((x+y)%L for x,y in zip(p,q))
  target=Counter({frozenset((p,add(p,d))):1 for p in sites for d in [(1,0),(0,1)]})
  dimer=Counter()
  for p in occ:
   a,b,c,d=[add(p,q) for q in [(0,0),(1,0),(0,1),(1,1)]]
   dimer[frozenset((a,d) if p[0]%2==0 else (b,c))]+=1
  assert len(target)==2*L*L and len(dimer)==L*L//2
  assert Counter(v for e in dimer for v in e)=={p:1 for p in sites}
  e1=Counter();e2=Counter();sg=Counter()
  for p in occ:
   # patch centered about unoccupied square center (p+(1,0))
   o=add(p,(1,0));cent=[add(o,t) for t in ((-1,0),(0,1),(1,0),(0,-1))]
   for q in cent:
    a,b,c,d=[add(q,r) for r in [(0,0),(1,0),(0,1),(1,1)]]
    for pair in [(a,b),(a,c),(b,d),(c,d)]:e1[frozenset(pair)]+=1
    e2[frozenset((a,d) if q[0]%2==0 else (b,c))]+=1
    sg[q]+=(-1)**q[0]
  assert e1==Counter({e:4 for e in target}) and e2==Counter({e:4 for e in dimer})
  assert sg==Counter({p:4*(-1)**p[0] for p in occ})
  print('literal geometry',L,'PASS',flush=True)
def calculate(macro,local):
 # reverse coordinate/basis to avoid shared sparse assembly.
 cells=((0,0),(1,1),(2,0),(1,-1))
 coords=sorted({(x+u,y+v) for x,y in cells for u,v in it.product(range(2),repeat=2)},reverse=True)
 assert len(coords)==12
 idx={x:i for i,x in enumerate(coords)}
 W=[w for w in range(4095,-1,-1) if w.bit_count()==6];loc={w:i for i,w in enumerate(W)};n=len(W);assert n==924
 eyeI=eye(n,format='csr',dtype=np.int64)
 def mat(triples):
  rows,cols,data=zip(*triples);return csr_matrix((np.array(data,dtype=np.int64),(rows,cols)),shape=(n,n))
 def spin(i,j,weight):
  # weight times Pauli dot = four times spin dot
  v=[]
  for ci,w in enumerate(W):
   same=((w>>i)^(w>>j))&1==0
   v.append((ci,ci,weight if same else -weight))
   if not same:v.append((loc[w^((1<<i)|(1<<j))],ci,2*weight))
  return mat(v)
 def chi(i,j,k):
  # direct Levi-Civita Pauli XYZ; Y contributes i times Z sign, build 8chi/i then divide 2.
  v=[]
  for ci,w in enumerate(W):
   tmp=Counter()
   for p in it.permutations((0,1,2)):
    sign=(-1)**sum(p[a]>p[b] for a in range(3) for b in range(a+1,3));dest=w
    for a,s in zip((i,j,k),p):
     if s in (1,2):sign*=(-1)**((w>>a)&1)
     if s in (0,1):dest^=1<<a
    tmp[dest]+=sign
   for dest,x in tmp.items():
    assert x%2==0
    if x:v.append((loc[dest],ci,x//2))
  return mat(v)
 def cert(X,den):
  A=X.toarray();assert np.array_equal(A,A.T)
  assert max(abs(int(A.max())),abs(int(A.min())))<2**52 and den<2**52
  # independent reverse basis, different shift and scale
  s=1<<34
  L=cholesky(A.astype(float)/den-0.00000005*np.eye(n),lower=True,check_finite=True)
  z=np.rint(L*s);assert np.max(np.abs(z))<2**52
  z=fmpz_mat(z.astype(np.int64).tolist())
  R=fmpz_mat(A.tolist())*(s*s)-den*(z*z.transpose())
  assert R==R.transpose()
  m=min(2*int(R[i,i])-sum(abs(int(R[i,j])) for j in range(n)) for i in range(n))
  assert m>0;return m
 U=F(-216257539,500000000)
 for p in (0,1):
  H=0;C=Counter();R=0;S=0
  for x,y in cells:
   a,b,c,d=[idx[q] for q in [(x,y),(x+1,y),(x,y+1),(x+1,y+1)]]
   H+=sum(spin(i,j,4) for i,j in ((a,b),(a,c),(b,d),(c,d)))
   if (x+p)%2==0:H+=spin(a,d,5);j1,j2=chi(a,b,d),chi(a,d,c)
   else:H+=spin(b,c,5);j1,j2=chi(a,b,c),chi(b,d,c)
   for lab,s in [('sum',1),('diff',-1)]:
    q=j1+s*j2
    for stag,t in [('',1),('_stag',(-1)**x)]:
     C[lab+stag]=C.get(lab+stag,0)+t*q
   R-=j1@j2+j2@j1
   S-=j1@j1+j2@j2
  for r in [x for x in macro if x['parity']==p]+[x for x in local['rows'] if x['parity']==p]:
   lab=r['channel']
   if lab in C:
    j=C[lab];assert (j+j.T).nnz==0;Q=-(j@j);qden=1024
   else:Q={'cross_hi':R,'cross_neg':-R,'local_square_hi':S}[lab];qden=128
   gg=F(r['g']);den=lcm(gg.denominator,qden);X=int(gg*den)*eyeI-(den//qden)*Q
   g=cert(X,den)
   if 'lam' in r:
    lam,c=F(r['lam']),F(r['c']);den=lcm(160,(lam/qden).denominator,c.denominator)
    X=(den//160)*H-int(den*lam/qden)*Q-int(den*c)*eyeI;t=cert(X,den)
    val=(U-c)/lam;assert val==F(r['cap'])<gg
    for T,z in r.get('thermal',{}).items():assert min(gg,val+F(7,10)*F(T)/lam)==F(z)
    print('PASS',p,lab,g,t,str(val),flush=True)
   else:print('PASS',p,lab,g,flush=True)
 for r in local['local_lower']:
  T=F(r['T']);e=U+F(7,10)*T;Ht=e/F(4,5)+F(3,4)*F(1,8)
  assert (3-4*Ht)/32==F(r['local_square_lower'])
 print('all 26 independent directed PSD + exact endpoints PASS',flush=True)

if __name__=='__main__':
 import sys
 geom();calculate(json.load(open(sys.argv[1])),json.load(open(sys.argv[2])))
