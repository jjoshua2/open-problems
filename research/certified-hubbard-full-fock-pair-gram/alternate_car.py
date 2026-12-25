from fractions import Fraction as F
from itertools import product
import numpy as np
from collections import defaultdict
def step(w,i,creation):
 bit=(w>>i)&1
 if bit==int(creation):return None,0
 # exterior product inserted/removed with count of occupied lower modes
 return w^(1<<i),(-1)**((w&((1<<i)-1)).bit_count())
def word(w,ops):
 sign=1
 for i,d in ops[::-1]:
  w,s=step(w,i,d);sign*=s
  if not sign:return None,0
 return w,sign
def mat(ops,n=4):
 A=np.zeros((1<<n,1<<n),np.int64)
 for w in range(1<<n):
  z,s=word(w,ops)
  if s:A[z,w]+=s
 return A
for order in [[(0,0),(0,1),(1,0),(1,1)],[(0,0),(1,0),(0,1),(1,1)],[(1,1),(0,0),(1,0),(0,1)]]:
 m={x:i for i,x in enumerate(order)}
 c=lambda i,s,d:(m[i,s],d)
 N={(i,s):mat([c(i,s,1),c(i,s,0)])for i,s in order}
 I=np.eye(16,dtype=np.int64)
 P=[mat([c(i,1,0),c(i,0,0)])for i in (0,1)]
 B=mat([c(1,1,0),c(0,0,0)])-mat([c(1,0,0),c(0,1,0)])
 L=[mat([c(0,s,1),c(1,s,0)])+mat([c(1,s,1),c(0,s,0)])for s in (0,1)]
 xp=(P[0]+P[1]).T@B;xp+=xp.T.copy()
 xh=-B@(P[0]+P[1]).T;xh+=xh.T.copy()
 assert np.array_equal(xp,sum((N[0,1-s]+N[1,1-s])@L[s] for s in (0,1)))
 assert np.array_equal(xh,sum((2*I-N[0,1-s]-N[1,1-s])@L[s]for s in(0,1)))
 d=[N[i,0]@N[i,1] for i in (0,1)];e=[(I-N[i,0])@(I-N[i,1]) for i in(0,1)];s=[I-d[i]-e[i]for i in(0,1)]
 sp=[mat([c(i,0,1),c(i,1,0)])for i in (0,1)];z=[N[i,0]-N[i,1]for i in(0,1)]
 P4=s[0]@s[1]-z[0]@z[1]-2*(sp[0]@sp[1].T+sp[0].T@sp[1])
 assert np.array_equal(2*B.T@B,P4+2*(d[0]@s[1]+s[0]@d[1])+4*d[0]@d[1])
 assert np.array_equal(2*B@B.T,P4+2*(e[0]@s[1]+s[0]@e[1])+4*e[0]@e[1])
 # eigen projector P4 on actual singly occupied singlet; rank1
 assert np.array_equal(P4@P4,4*P4) and np.trace(P4)==4
print('alternate exterior monomial 3 orders full CAR and pair Gram PASS')
# independent spin-major 6-site basis, directly classify defect-single pair by local symbols and unique carrier spin.
N=6;E=[(i,i+1)for i in range(N)if i%3!=2]+[(i,i+3)for i in range(3)]
def occ(w,i):return ((w>>i)&1,(w>>(i+N))&1)
def defect(w):return sum((1<<i) for i in range(N)if sum(occ(w,i))!=1)
blocks=defaultdict(dict)
for w in range(1<<(2*N)):
 for i,j in E:
  oi,oj=occ(w,i),occ(w,j)
  if (sum(oi)==1)==(sum(oj)==1):continue
  d,s=(i,j)if sum(oi)!=1 else(j,i)
  od,os=occ(w,d),occ(w,s)
  if sum(od)==0:src,dst=s,d;sig=os.index(1);kind=-1
  else:src,dst=d,s;sig=os.index(0);kind=1
  z,sg=word(w,[(dst+sig*N,1),(src+sig*N,0)])
  assert sg in (-1,1)
  a,b=defect(w),defect(z);assert a^b==(1<<i)|(1<<j)
  assert sum(sum(occ(w,i))==2 for i in range(N))==sum(sum(occ(z,i))==2 for i in range(N))
  assert w not in blocks[a,b];blocks[a,b][w]=(z,sg*kind)
for (a,b),v in blocks.items():
 assert len(v)==len({z for z,s in v.values()})
 for w,(z,s) in v.items():assert blocks[b,a][z]==(w,s)
assert len(blocks)==224
print('alternate spin-major explicit symbol 224 partial permutations both directions PASS')
# independent star spectral angular momentum algebra: (m+1)/2 singlet sum maximum, direct exact integer matrix verify PSD for m<=4.
for m in range(1,5):
 n=m+1;I=np.eye(1<<n,dtype=int);Psum=np.zeros_like(I)
 for j in range(1,n):
  for w in range(1<<n):
   z=w^((1<<j)|1)if ((w>>j)&1)!=(w&1)else w
   Psum[w,w]+=1;Psum[z,w]-=1
 # 2 P_s =I-SWAP; 2 sum P_s <=m+1. Exact semidefinite pivot LDL via Fraction.
 A=(m+1)*I-Psum;A=[[F(int(v))for v in r]for r in A]
 for k in range(len(A)):
  d=A[k][k];assert d>=0
  if not d:assert all(A[j][k]==0 for j in range(k+1,len(A)));continue
  for i in range(k+1,len(A)):
   for j in range(i,len(A)):A[j][i]=A[i][j]=A[i][j]-A[i][k]*A[j][k]/d
print('all 4 exact spin-star PSDs PASS')
