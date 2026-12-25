import numpy as np,itertools as it,sys,json
from scipy.sparse import csr_matrix,eye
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
 s=1<<32;A=A.toarray();assert np.array_equal(A,A.T)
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
 H=0;R=0;S=0
 for x,y in cells:
  a,b,c,d=[ind[p]for p in [(x,y),(x+1,y),(x,y+1),(x+1,y+1)]]
  H+=sum(4*(2*P(i,j)-I)for i,j in [(a,b),(b,d),(d,c),(c,a)])
  if (x+parity)%2==0:H+=5*(2*P(a,d)-I);j1,j2=J(a,b,d),J(a,d,c)
  else:H+=5*(2*P(b,c)-I);j1,j2=J(a,b,c),J(b,d,c)
  R+=-(j1@j2+j2@j1);S+=-(j1@j1+j2@j2)
 # signed sym corr average over 4 occupied squares =R/128. local square mean over 8 triangles = S/128.
 for k,Q in [('cross_hi',R),('cross_neg',-R),('local_square_hi',S)]:
  g={'cross_hi':F(128992,10**6),'cross_neg':F(99087,10**6),'local_square_hi':F(187501,10**6)}[k]
  den=lcm(g.denominator,128);X=int(den*g)*I-(den//128)*Q;a=check(X,den,F(1,10**7))
  if k=='cross_hi':
   rows.append(dict(parity=parity,channel=k,g=str(g),geom_margin=a));continue
  lam={'cross_neg':F(5,4),'local_square_hi':F(356,25)}[k]
  c=F(inp['localw'][str(parity)][k])
  den=lcm(160,(lam/128).denominator,c.denominator);X=(den//160)*H-int(den*lam/128)*Q-int(den*c)*I;b=check(X,den,F(1,10**6))
  val=(U-c)/lam;assert val<g
  rows.append(dict(parity=parity,channel=k,g=str(g),lam=str(lam),c=str(c),cap=str(val),dec=float(val),geom_margin=a,energy_margin=b))
  print('PASS',parity,k,float(val),a,b,flush=True)
# local χ² exact identity per triangle, direct full8 bit swap, not borrowed spin normalization
i8=np.eye(8,dtype=np.int64)
def p8(i,j):
 r=np.zeros((8,8),np.int64)
 for w in range(8):r[w^((1<<i)|(1<<j)) if (w>>i^w>>j)&1 else w,w]=1
 return r
z=p8(0,1)@p8(1,2)-p8(1,2)@p8(0,1);kt=sum(2*p8(i,j)-i8 for i,j in it.combinations(range(3),2))
assert np.array_equal(-2*z@z,3*i8-kt)
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);xyz=[X,Y,Z]
chi=sum((1 if ((a-b)*(b-c)*(a-c))<0 else -1)*np.kron(np.kron(xyz[c],xyz[b]),xyz[a]) for a,b,c in it.permutations(range(3)))/8
assert np.array_equal(4*chi,1j*z)
# local variance lower via Htri=e/g+(2−1/g)D, D<=1/8 per site; T entropy transfer.
lows=[]
for T in [F(0),F(1,50),F(1,20),F(1,10),F(1,5)]:
 e=U+F(7,10)*T;Ht=e/F(4,5)+F(3,4)*F(1,8);val=(3-4*Ht)/32
 lows.append(dict(T=str(T),local_square_lower=str(val),dec=float(val)))
print(json.dumps(dict(rows=rows,local_lower=lows)))
