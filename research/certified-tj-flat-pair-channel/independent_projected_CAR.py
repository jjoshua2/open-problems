
from itertools import product,permutations
from collections import defaultdict
def basis(n):return [(sum((a==1)<<i for i,a in enumerate(s)),sum((a==2)<<i for i,a in enumerate(s)))for s in product(range(3),repeat=n)]
def an(z,k,spin):
 if not z[spin]>>k&1:return None,0
 sign=(-1)**((z[spin]&((1<<k)-1)).bit_count()+(z[0].bit_count()if spin else 0))
 a=list(z);a[spin]^=1<<k
 return tuple(a),sign
def B(n,i,j):
 R=defaultdict(int)
 for a in basis(n):
  for s in (0,1):
   z,c=an(a,i,s)
   if c:
    w,d=an(z,j,1-s)
    if d:R[w,a]+=(-1)**s*c*d
 return {k:v for k,v in R.items()if v}
def adj(A):return {(j,i):v for (i,j),v in A.items()}
def mul(A,B):
 R=defaultdict(int);I=defaultdict(list)
 for (i,j),v in B.items():I[i].append((j,v))
 for (i,j),v in A.items():
  for k,w in I[j]:R[i,k]+=v*w
 return {k:v for k,v in R.items()if v}
def mult(A,c):return {k:v*c for k,v in A.items()if v*c}
def h(x,i):return not ((x[0]|x[1])>>i&1)
def diag(n,f,c=1):return {(x,x):c for x in basis(n)if f(x)}
for i,j,k in permutations(range(3)):
 a=B(3,i,j);b=B(3,i,k)
 assert a==B(3,j,i) and b==B(3,k,i)
 P=mul(adj(a),a);Q=mul(adj(b),b)
 assert mul(a,adj(a))==diag(3,lambda x:h(x,i) and h(x,j),2)
 assert mul(P,P)==mult(P,2)
 X=mul(adj(a),b);Y=mul(b,adj(a))
 assert mul(adj(X),X)==mult(mul(diag(3,lambda x:h(x,j)),Q),2)
 assert mul(X,adj(X))==mult(mul(diag(3,lambda x:h(x,k)),P),2)
 assert mul(adj(Y),Y)==diag(3,lambda x:h(x,i) and h(x,j) and not h(x,k))
 assert mul(Y,adj(Y))==diag(3,lambda x:h(x,i) and h(x,k) and not h(x,j))
 assert X!=Y
for i,j,k,l in permutations(range(4)):
 a=B(4,i,j);b=B(4,k,l)
 assert mul(adj(a),b)==mul(b,adj(a))
print('spin-major projected CAR: six ordered shared-center orientations and 24 disjoint orientations PASS')
# Star bound analytic: spin-s neighbors combine with spin1/2 center,
# min S_i·S_A=−(s+1)/2 if s>0, else 0. For d neighbors, s<=d/2.
# Therefore d/4−S_i·S_A <=(d+1)/2 for d>=1. d=0 exact zero.
from fractions import Fraction as F
for d in range(1,5):
 for s2 in range(d%2,d+1,2):
  s=F(s2,2)
  for j2 in ({s2-1,s2+1} if s2 else {1}):
   j=F(j2,2)
   dot=(j*(j+1)-s*(s+1)-F(3,4))/2
   assert F(d,4)-dot<=F(d+1,2)
print('all angular-momentum star sectors d=1..4 PASS')
