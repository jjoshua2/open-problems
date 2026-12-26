from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import lcm,isqrt
import numpy as np, scipy.sparse as sp, json
U=F('-1.526695408');t=F(4);L=F('-9.331');mcap=F('.983')
# Exact occupied checkerboard orientations and adjacency.
for n,parity in product((4,6,8,12,16),(0,1)):
 sites=set(product(range(n),repeat=2));A=[];B=[]
 for x,y in sites:
  if (x+y)%2!=parity:continue
  P=frozenset(((x+i)%n,(y+j)%n)for i,j in product(range(2),repeat=2))
  (A if x%2==0 else B).append(P)
 for Q in(A,B):assert len(Q)==n*n//4 and Counter(i for v in Q for i in v)==Counter({i:1 for i in sites})
 E=Counter(tuple(sorted(p))for v in A+B for p in combinations(v,2));assert len(E)==3*n*n and set(E.values())=={1}
 axial={tuple(sorted((i,j)))for i in sites for j in (((i[0]+1)%n,i[1]),(i[0],(i[1]+1)%n))}
 diag={tuple(sorted((((x+i)%n,(y+j)%n),((x+1-i)%n,(y+1-j)%n))))for x,y in sites if (x+y)%2==parity for i,j in ((0,0),(0,1))}
 assert set(E)==axial|diag and not(axial&diag)
 for X,Y in((A,B),(B,A)):
  cnt=Counter()
  for p in Y:
   near=[q for q in X if p&q];assert len(near)==4 and all(len(p&q)==1 for q in near)and len(set().union(*near))==16 and p<=set().union(*near)
   cnt.update(near)
  assert len(cnt)==len(X)and set(cnt.values())=={4}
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
