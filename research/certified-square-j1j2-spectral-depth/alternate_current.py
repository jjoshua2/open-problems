# Independent operator test: alternate conventional spin basis and literal commutator,
# dense full local operators for 2-3 sites; all ordered Pauli current words checked by matrix multiplication.
import sympy as s
from itertools import product
I=s.eye(2); X=s.Matrix([[0,1],[1,0]]);Y=s.Matrix([[0,-s.I],[s.I,0]]);Z=s.diag(1,-1)
P=[X,Y,Z]
def w(N,terms):
 return s.kronecker_product(*[terms.get(i,I)for i in range(N)])
def eps(a,b,c):
 return (1 if ((b-a)%3==1 and (c-b)%3==1) else -1) if len({a,b,c})==3 else 0
for N in [2,3]:
 for i,j in product(range(N),repeat=2):
  if i==j:continue
  HD=sum((w(N,{i:p,j:p}) for p in P),s.zeros(2**N))/4
  for a in range(3):
   O=4*s.I*(HD*w(N,{i:P[a]})/2-w(N,{i:P[a]})*HD/2)
   target=sum((-eps(a,b,c)*w(N,{i:P[b],j:P[c]})for b,c in product(range(3),repeat=2)),s.zeros(2**N))
   assert O==target
   assert O==O.conjugate().T
# Check pair terms factor and sign using two-copy literal selected rational state (unnormalized).
from fractions import Fraction as F
for N in [2,3]:
 v=s.Matrix([s.Rational((i+1)*(-1)**i,2)+s.I*s.Rational(i%3,5)for i in range(2**N)])
 norm=(v.conjugate().T*v)[0];vv=s.kronecker_product(v,v)
 C=s.Rational(6,5);E=[(0,1,s.Rational(1)),(0,N-1,s.Rational(2,5))]if N==3 else [(0,1,s.Rational(2,5))]
 def e(A):return s.expand((v.conjugate().T*A*v)[0])/norm
 m=[[e(w(N,{i:p}))/2 for p in P]for i in range(N)]
 H=sum((J*sum((w(N,{i:p,j:p})for p in P),s.zeros(2**N))/4 for i,j,J in E),s.zeros(2**N))
 def dot2(a,b):return sum((w(2*N,{a:p,b:p}) for p in P),s.zeros(2**(2*N)))
 Q=(s.kronecker_product(H,s.eye(2**N))+s.kronecker_product(s.eye(2**N),H))/2
 Q-=C/4*sum((dot2(i,i+N)for i in range(N)),s.zeros(2**(2*N)))
 Q-=sum((J*(dot2(i,j+N)+dot2(j,i+N))/8 for i,j,J in E),s.zeros(2**(2*N)))
 f=e(H)-C*sum(sum(x*x for x in row)for row in m)-sum(J*sum(x*y for x,y in zip(m[i],m[j]))for i,j,J in E)
 assert s.simplify((vv.conjugate().T*Q*vv)[0]/norm**2-f)==0
print("PASS direct commutator, pair term factors and arbitrary complex pure copy controls")
