import numpy as np,itertools as it,sys,json
from scipy.sparse import csr_matrix,eye
from scipy.sparse.linalg import eigsh
from fractions import Fraction as F
from math import lcm
from flint import fmpz_mat
from collections import Counter
from scipy.linalg import cholesky
cells=[(0,0),(1,1),(2,0),(1,-1)]
sites=sorted({(x+u,y+v)for x,y in cells for u,v in it.product(range(2),repeat=2)});N=len(sites);ind={p:i for i,p in enumerate(sites)}
assert N==12
W=[w for w in range(1<<N)if w.bit_count()==N//2];pos={w:i for i,w in enumerate(W)};n=len(W);I=eye(n,format='csr',dtype=np.int64)
assert n==924
def P(i,j):
 y=[pos[w^((1<<i)|(1<<j)) if (w>>i^w>>j)&1 else w]for w in W]
 return csr_matrix((np.ones(n,np.int64),(y,list(range(n)))),shape=(n,n))
def J(a,b,c):return P(a,b)@P(b,c)-P(b,c)@P(a,b)
def check(A,den,eps):
 # Cholesky proposer at an explicit shifted interior point; full integer residual exact.
 s=1<<28;A=A.toarray();assert np.array_equal(A,A.T)
 assert np.max(np.abs(A))<2**52 and den<2**52
 L=cholesky(A.astype(float)/den-float(eps)*np.eye(n),lower=True,check_finite=True)
 R=np.rint(s*L);assert np.max(np.abs(R))<2**52
 R=fmpz_mat(R.astype(np.int64).tolist());X=fmpz_mat(A.tolist())*(s*s)-den*(R*R.transpose())
 margin=min(int(X[i,i])-sum(abs(int(X[i,j]))for j in range(n)if i!=j) for i in range(n))
 assert margin>0
 return margin
# exact actual cover for even finite tori, no aliases once L>=6: each square translated 4 times; each side belongs exactly one occupied square.
for L in [6,8,12,24]:
 O={(i,j)for i,j in it.product(range(L),repeat=2)if i%2==j%2};p=Counter();ed=Counter()
 for x,y in O:
  for a,b in cells:
   v=((x+a)%L,(y+b)%L);p[v]+=1
   a,b=v
   q=[(a,b),((a+1)%L,b),(a,(b+1)%L),((a+1)%L,(b+1)%L)]
   for i,j in [(0,1),(1,3),(3,2),(2,0)]:ed[frozenset((q[i],q[j]))]+=4
   i,j=(0,3)if a%2==0 else(1,2);ed[frozenset((q[i],q[j]))]+=5
 assert p=={v:4 for v in O};assert Counter(ed.values())=={16:2*L*L,20:L*L//2}
 # mode sign (-1)^x factors exactly; every local square occurs four times regardless of sign
 sg=Counter()
 for x,y in O:
  for a,b in cells:
   v=((x+a)%L,(y+b)%L);sg[v]+=(-1)**(x+a)
 assert sg=={v:4*(-1)**v[0]for v in O}
U=F(-216257539,500000000)
inp=json.loads(sys.stdin.read())
source=inp['source'];raw=source['raw'].encode()
import hashlib
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==source['sha']=='6dc875bb3d279a01321a5e9286b4d948d1b23cf8'
a=json.loads(raw,parse_float=F);assert a['instance_id']=='ShastrySutherland/square_inf_J0.8_Jd1' and a['params']=={'J':F(4,5),'Jd':1}
# potential source params field differs? inspect frozen raw.
rows=[]
for parity in [0,1]:
 H=0;C={k:0 for k in ['sum','diff','sum_stag','diff_stag']}
 for x,y in cells:
  a,b,c,d=[ind[p]for p in [(x,y),(x+1,y),(x,y+1),(x+1,y+1)]]
  H+=sum(4*(2*P(i,j)-I)for i,j in [(a,b),(b,d),(d,c),(c,a)])
  if (x+parity)%2==0:H+=5*(2*P(a,d)-I);j1,j2=J(a,b,d),J(a,d,c)
  else:H+=5*(2*P(b,c)-I);j1,j2=J(a,b,c),J(b,d,c)
  C['sum']+=j1+j2;C['diff']+=j1-j2;C['sum_stag']+=(-1)**x*(j1+j2);C['diff_stag']+=(-1)**x*(j1-j2)
 # H physical patch/8=Hnum/160; Q=(sum eight physical chi/8)^2=−C²/1024
 for k,v in C.items():
  assert (v+v.T).nnz==0;Q=-v@v
  # exact selected rational caps from numerical bounded screening; same weights both parity classes.
  # mode geometry cap, tilt lambda and lower c proposed from first parity and separate parity verification
  if 'witness' in inp:
   w=inp['witness'][str(parity)][k];g,lam,c=map(F,[w['g'],w['lam'],w['c']])
  else:
   g=F(int(np.ceil(eigsh(Q.astype(float)/1024,k=1,which='LA',tol=1e-11,return_eigenvectors=False)[0]*10**6))+10,10**6)
   lam={'sum':F(831,100),'diff':F(323,100),'sum_stag':F(61,10),'diff_stag':F(323,100)}[k]
   z=eigsh(H.astype(float)/160-float(lam)*Q/1024,k=1,which='SA',tol=1e-11,return_eigenvectors=False)[0]
   c=F(int(np.floor(z*10**6))-10,10**6)
  den=lcm(g.denominator,1024);X=int(den*g)*I-(den//1024)*Q
  a=check(X,den,F(1,10**6))
  den=lcm(160,(lam/1024).denominator,c.denominator);X=(den//160)*H-int(den*lam/1024)*Q-int(den*c)*I
  b=check(X,den,F(1,10**6))
  val=(U-c)/lam;assert val<g
  rows.append(dict(parity=parity,channel=k,g=str(g),lam=str(lam),c=str(c),cap=str(val),dec=float(val),geom_margin=a,energy_margin=b))
  print('PASS',parity,k,str(g),float(val),a,b,flush=True)
print(json.dumps(rows))
