# Independent exact electronic PH, determinant DPP and dimer sector checks.
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
import sympy as S
def hop(n,p,seam):
 states=[sum(1<<j for j in c)for c in combinations(range(n),p)]
 K=S.zeros(len(states));idx={s:i for i,s in enumerate(states)}
 for a,b,z in [(i,i+1,1)for i in range(n-1)]+[(n-1,0,seam)]:
  for s in states:
   if ((s>>a)&1)==((s>>b)&1):continue
   lo,hi=sorted((a,b));phase=(-1)**((s&((1<<hi)-(1<<(lo+1)))).bit_count())
   t=s^(1<<a)^(1<<b);K[idx[t],idx[s]]+=phase*z
 return states,K
for n in (4,6):
 for seam in (1,-1):
  p=n//2;states,K=hop(n,p,seam);ix={s:i for i,s in enumerate(states)};P=[ix[((1<<n)-1)^s]for s in states]
  # Staggered PH complement has no sign: η_j times annihilation sign (-1)^j cancel for descending j.
  assert K.extract(P,P)==K
  for u,d in product(states,repeat=2):
   D=(u&d).bit_count();Dp=(u&(((1<<n)-1)^d)).bit_count()
   assert D+Dp==p
  print('PH fixed half sector exact K invariance, D complements',n,seam,len(states))
# Verify grand free fermion DPP expansion and Fischer factorization directly in exact rational 4-site example.
B=S.Matrix([[4,1,0,-1],[1,4,1,0],[0,1,4,1],[-1,0,1,4]])/3
assert all(x>0 for x in B.eigenvals()) if False else B.det()>0
# Strict diagonal dominant SPD, AP seam sign in real one-body example.
assert all(B[i,i]>sum(abs(B[i,j])for j in range(4)if i!=j)for i in range(4))
G=B*(S.eye(4)+B).inv();sets=[q for n in range(5)for q in combinations(range(4),n)]
def minor(M,X):return M.extract(X,X).det() if X else S.Integer(1)
dB={a:minor(B,a)for a in sets};dG={a:minor(G,a)for a in sets};assert sum(dB.values())==(S.eye(4)+B).det()
for x in (S.Rational(1,2),S.Rational(3,2),S.Integer(5)):
 direct=sum(dB[a]*dB[b]*(1+x)**len(set(a)&set(b))for a,b in product(sets,repeat=2))
 exact=(S.eye(4)+B).det()**2*sum(x**len(a)*dG[a]**2 for a in sets)
 assert direct==exact
 rhs=(S.eye(4)+B).det()**2
 for tile in ((0,1),(2,3)):
  sub=[a for a in sets if set(a)<=set(tile)];rhs*=sum(x**len(a)*dG[a]**2 for a in sub)
 assert direct<=rhs
 print('DPP positive expansion exact and Fischer bound',x)
# Direct two-site spinful dimer Fock Hamiltonian, particle sectors and exact characteristic polynomials.
t=S.Rational(3,5)
for u in (S.Rational(7,4),S.Rational(-5,3),S.Integer(0)):
 for nu,nd in product(range(3),repeat=2):
  up,Ku=hop(2,nu,0);dn,Kd=hop(2,nd,0) # seam weight0, single unique bond
  H=-t*(S.kronecker_product(Ku,S.eye(len(dn)))+S.kronecker_product(S.eye(len(up)),Kd))
  H+=S.diag(*[u*(a&b).bit_count()for a,b in product(up,dn)])
  E={(0,0):[0],(1,0):[-t,t],(0,1):[-t,t],(2,0):[0],(0,2):[0],(1,1):[0,u,(u-S.sqrt(u*u+16*t*t))/2,(u+S.sqrt(u*u+16*t*t))/2],(2,1):[u-t,u+t],(1,2):[u-t,u+t],(2,2):[2*u]}[nu,nd]
  x=S.Symbol('x');assert S.expand(S.prod(x-e for e in E))==H.charpoly(x).as_expr().expand()
 print('DIMER exact all9 sectors sign',u)
