from itertools import product,combinations
import sympy as S
states=list(product((-1,0,1),repeat=3));ix={m:i for i,m in enumerate(states)};n=len(states);I=S.eye(n)
X=[];P=[];T=[]
for a,b in combinations(range(3),2):
 A=S.zeros(n);W=S.zeros(n)
 for i,m in enumerate(states):
  A[i,i]=m[a]*m[b]
  for d in (-1,1):
   z=list(m);z[a]+=d;z[b]-=d
   if tuple(z)in ix:A[ix[tuple(z)],i]=1
  z=list(m);z[a],z[b]=z[b],z[a];W[ix[tuple(z)],i]=1
 assert A==A.T and W==W.T and W*W==I
 Q=I-(A*A+A)/2
 assert Q== (I-W)/2 and Q*Q==Q
 X.append(A);P.append(Q);T.append(W)
C=6*I+2*sum(X,S.zeros(n));Y=sum(P,S.zeros(n))
assert C*Y==Y*C
def proj(A,vals,u):
 Q=I
 for v in vals:
  if v!=u:Q=Q*(A-v*I)/(u-v)
 assert Q*Q==Q and Q==Q.T
 return Q
rows={}
for j in range(4):
 Pj=proj(C,[0,2,6,12],j*(j+1))
 for p in (S.Rational(0),S.Rational(3,2),S.Rational(3)):
  Q=Pj*proj(Y,[0,S.Rational(3,2),3],p)
  assert Q*Q==Q and Q==Q.T
  if Q.trace():rows[j,p]=int(Q.trace())
assert rows=={(0,3):1,(1,0):3,(1,S.Rational(3,2)):6,(2,S.Rational(3,2)):10,(3,0):7}
print('exact 27-dimensional triple Casimir/P1 joint multiplicities',rows,'PASS')
