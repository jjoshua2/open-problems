from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import lcm,isqrt
import numpy as np, scipy.sparse as sp, json
U=F('-1.462948907');t=F(23,4);L=F('-10.79515');mcap=F('.983')
# Explicit physical cubic FCC primitive basis, integer scaled.
from itertools import product,combinations
from collections import Counter
E=((0,0,0),(-1,0,0),(0,-1,0),(0,0,-1))
a=((0,2,2),(2,0,2),(2,2,0))
def add(x,y): return tuple(u+v for u,v in zip(x,y))
def neg(x):return tuple(-u for u in x)
def pos(r):return tuple(sum(r[i]*a[i][j]for i in range(3))for j in range(3))
def mul(k,x):return tuple(k*u for u in x)
delta=[add(pos(d),(1,1,1))for d in E]
assert set(delta)=={(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)}
# Doubled midpoints of A(r)→B(r+E[i]) physical diamond edge.
def mid(r,i):return add(mul(2,pos(r)),delta[i])
# Infinite geometry exact nearest neighbors: displacement length²8 requires each
# component of 2pos(q) within ±4, hence q_j+q_k bounded1, |q_i|≤1.5.
b0=(0,0,0);cnt=Counter()
for i in range(4):
 for j in range(4):
  for q in product(range(-2,3),repeat=3):
   if q==b0 and i==j:continue
   s=add(mid(q,j),neg(mid(b0,i)))
   nn=sum(x*x for x in s)==8
   touch=(q==b0 or add(q,E[j])==E[i])
   assert nn==touch
   if nn:cnt[i]+=1
assert set(cnt.values())=={6}
# Distinct edge labels/site, physical line graph tetra around A/B.
for size in (3,4,5,6,8):
  C=list(product(range(size),repeat=3));sites=set((r,i)for r in C for i in range(4));N=len(sites)
  mod=lambda r:tuple(x%size for x in r)
  A=[frozenset((r,i)for i in range(4))for r in C]
  B=[frozenset((mod(add(r,neg(d))),i)for i,d in enumerate(E))for r in C]
  assert len(A)==len(B)==N//4
  for T in(A,B):assert Counter(s for p in T for s in p)==Counter({s:1 for s in sites})
  edges=Counter(tuple(sorted(p))for T in (A,B)for t in T for p in combinations(t,2))
  assert len(edges)==3*N and set(edges.values())=={1}
  # reverse lookup each site has exactly one tile of each orientation.
  lookup={s:p for p in A for s in p};lookupB={s:p for p in B for s in p}
  pairs=[]
  for X,Y,fwd in ((A,B,lookup),(B,A,lookupB)):
   count=Counter()
   for p in Y:
    near={fwd[s]for s in p}
    assert len(near)==4 and all(len(p&q)==1 for q in near)and len(set().union(*near))==16 and p<=set().union(*near)
    count.update(near)
    if fwd is lookup:pairs.extend((q,p)for q in near)
   assert len(count)==len(X)and set(count.values())=={4}
  assert len(pairs)==N and len(set(pairs))==N
  ec=Counter(tuple(sorted(e))for p,q in pairs for T in(p,q)for e in combinations(T,2));co=Counter(i for p,q in pairs for i in p|q)
  assert set(ec)==set(edges)and set(ec.values())=={4}and set(co.values())=={7}
print('FCC nearest-neighbor/disjoint diamond A/B patch geometry literal exact')
def spinmat(N,m0):
 S=[s for s in product(range(-1,2),repeat=N)if not m0 or sum(s)==0]
 at={s:i for i,s in enumerate(S)};n=len(S);I=sp.eye(n,format='csr',dtype=np.int64)
 def SS(i,j):
  row=[];col=[];val=[]
  for k,s in enumerate(S):
   if s[i]*s[j]:row.append(k);col.append(k);val.append(s[i]*s[j])
   for d in(-1,1):
    if -1<=s[i]+d<=1 and -1<=s[j]-d<=1:
     r=list(s);r[i]+=d;r[j]-=d;row.append(at[tuple(r)]);col.append(k);val.append(1)
  return sp.csr_matrix((np.array(val,np.int64),(row,col)),shape=(n,n))
 return S,at,I,SS
def normrow(A):
 return int(np.abs(A).sum(axis=1).max())
def mul(A,B):
 assert normrow(A)*normrow(B)<2**60
 return (A@B).tocsr()
def eq(A,B):
 C=A-B;C.eliminate_zeros();return C.nnz==0
def tetra(I,SS,s):
 H=sum((SS(i,j)for i,j in combinations(s,2)),0*I)
 # spin1 dot eigenvalues in tetra: F(F+1)/2−4.
 PP=mul(mul(mul(H+3*I,H+I),H-2*I),H-6*I)
 assert eq(PP,PP.T)and eq(mul(PP,PP),180*PP)and eq(mul(H,PP),-4*PP)
 return H,PP
# Full physical 81-state rank3 erasure. P=PP/180, X matrix units; verify PXP=Tr(X) P/3.
S,at,I,SS=spinmat(4,False);H,PP=tetra(I,SS,range(4));assert int(PP.diagonal().sum())==540
for i in range(4):
 for a,b in product(range(-1,2),repeat=2):
  row=[];col=[]
  for k,s in enumerate(S):
   if s[i]==b:
    q=list(s);q[i]=a;row.append(at[tuple(q)]);col.append(k)
  X=sp.csr_matrix((np.ones(len(row),np.int64),(row,col)),shape=I.shape)
  assert eq(mul(mul(PP,X),PP),60*PP if a==b else 0*PP)
# Exact triple singlet rank1 for pair-family obstruction: C3 min−3, polynomial P=−(H+2)H(H−3)/18.
S,at,I,SS=spinmat(3,False);H=sum((SS(i,j)for i,j in combinations(range(3),2)),0*I)
Q=-mul(mul(H+2*I,H),H-3*I)
assert int(Q.diagonal().sum())==18 and eq(mul(Q,Q),18*Q)and eq(mul(H,Q),-3*Q)
assert 4*U+7>0
# Encoded SU2 all-good eight integer spins, one Mz=0 sector suffices because all scalar irreps include Mz0.
S,at,I,SS=spinmat(8,True);n=len(S);assert n==1107
H,PP=tetra(I,SS,range(4))
RR=0*I
for i in range(4):
 x=SS(i,i+4);q=mul(x+I,x-I);assert eq(mul(q,q),3*q)and eq(mul(x,q),-2*q);RR+=q
assert eq(RR,RR.T)
# R=RR/12, P=PP/180. Aint exactly D*(mI−M) or D*(K'−t M−LI).
D=lcm(180,12,L.denominator,mcap.denominator)
A=int(mcap*D)*I-D//12*RR+D//180*PP
B=D*H-int((3+L)*D)*I-int((1+t)*D/12)*RR+int(t*D/180)*PP
assert eq(A,A.T)and eq(B,B.T)
# Float Cholesky strictly proposal: exact residual after quantized triangular Q.
# Gram use int64 only after exact Cauchy bound on all partial absolute sums.
def gram_certificate(A):
 V=A.toarray()
 Q=np.rint(np.linalg.cholesky(V.astype(float)/D-.0002*np.eye(n))*(1<<26)).astype(np.int64)
 qnorm=max(sum(int(x)**2 for x in row)for row in Q);assert qnorm<2**62
 G=Q@Q.T;assert np.array_equal(G,G.T)
 # Residual denominator D*2^52; strict row dominance means positive definite. No float in decision.
 sc=1<<52;mins=None
 for i in range(n):
  diag=int(V[i,i])*sc-D*int(G[i,i])
  radius=sum(abs(int(V[i,j])*sc-D*int(G[i,j]))for j in range(n)if j!=i)
  margin=diag-radius
  assert margin>0,(i,margin)
  mins=margin if mins is None else min(mins,margin)
 return mins,qnorm
print('geometry exact DD',gram_certificate(A),flush=True)
print('energy exact DD',gram_certificate(B),flush=True)
b=(4*U-L)/(2*t);G=mcap*mcap/4
assert 0<b*b<G<F(1,4)
def sqrtup(x):
 D=10**18;v=F(isqrt(x.numerator*D*D//x.denominator),D)
 return v if v*v==x else v+F(1,D)
def up(x,D=10**12):return F(-(-x.numerator*D//x.denominator),D)
# ln3<1.1 from exp(1.1)>3 via positive Taylor terms to sixth.
from math import factorial
assert sum(F(11,10)**j/factorial(j)for j in range(6))>3
rows=[]
for T in map(F,['.005','.01','.02','.03','.05','.08','.1','.12','.14','.16','.18','.2','.25','.3','.4']):
 e=F(11,10)*T;a=b+2*e/t;c=2*e*G/t
 x=(a*b+sqrtup((a*b)**2+4*a*c))/2
 rows.append([str(T),str(up(min(x,G))),x<G])
assert sum(row[2]for row in rows)==10
print('ground',str(b*b),'geometry',str(G))
print('ROWS',json.dumps(rows))
