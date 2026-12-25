from fractions import Fraction as F
import json, random
from itertools import combinations
import sympy as S
rng=random.Random(4353)
def states(n,k):return [sum(1<<j for j in a) for a in combinations(range(n),k)]
def op(v,i,create):
 if bool(v>>i&1)==create:return None,0
 return v^(1<<i),(-1)**((v&((1<<i)-1)).bit_count())
def prod_expect(vec,ops):
 e=0
 for k,w in vec.items():
  v=k;s=1
  for i,c in reversed(ops):
   v,t=op(v,i,c)
   if not t:s=0;break
   s*=t
  if s and v in vec:e+=S.conjugate(vec[v])*s*w
 return S.expand(e)
def marg(vec,A,B):
 p=[0]*4
 for k,w in vec.items():p[2*((k>>A)&1)+((k>>B)&1)]+=S.expand(w*S.conjugate(w))
 z=prod_expect(vec,[(A,True),(B,False)])
 return p,z
for j in range(30):
 # 5 modes/copy; deliberately widely separated and reversed local labels.
 A,B=(0,4) if j%2 else (4,1)
 n1=j%4+1;n2=(j+1)%4+1
 v={k:rng.randint(-2,2)+S.I*rng.randint(-2,2) for k in states(5,n1)}
 w={k:rng.randint(-2,2)+S.I*rng.randint(-2,2) for k in states(5,n2)}
 p,z=marg(v,A,B);q,y=marg(w,A,B)
 full={a|(b<<5):c*d for a,c in v.items()for b,d in w.items()}
 diag=[0]*4
 for k,a in full.items():
  aa=[(k>>i)&1 for i in (A,A+5)];bb=[(k>>i)&1 for i in (B,B+5)]
  if sum(aa)==sum(bb)==1:diag[2*aa[1]+bb[1]]+=S.expand(a*S.conjugate(a))
 assert diag==[p[3]*q[0],p[2]*q[1],p[1]*q[2],p[0]*q[3]]
 # Direct CAR logical offdiagonal with no explicit permutation or partial trace.
 # Logical A0,B1 <- A1,B0 equals c_A0† c_A1 c_B1† c_B0.
 off=prod_expect(full,[(A,True),(A+5,False),(B+5,True),(B,False)])
 assert S.expand(off+z*S.conjugate(y))==0
 # number-preserving local X acts with positive unit amplitude in local ordered 1-particle space
 for c in (0,1):
  k,s=op(1<<c,c,False);l,t=op(k,1-c,True)
  assert l==1<<(1-c) and s*t==1
print('30 independent direct 10-mode complex fixed-number CAR product/spectator controls PASS')
# All 128 physical nearest-neighbor bonds from modular unique edge cover
edges={tuple(sorted((x+8*y,(x+dx)%8+8*((y+dy)%8))))for x in range(8)for y in range(8)for dx,dy in [(1,0),(0,1)]}
assert len(edges)==128 and {sum(v in e for e in edges)for v in range(64)}=={4}
v4={r['V']:F(r['new']['negativity_lo']) for r in json.load(open('v4.json'))}
prior={r['V']:r for r in json.load(open('prior.json'))}
for r in json.load(open('rows.json')):
 V,T=r['V'],r['T']
 B=v4[V] if T=='0' else (max(F(0),v4[1]-F(329,1000)*F(T)) if V==1 else F(prior[V]['canonical_neg'][T]))
 assert F(r['nu_lower'])==B and r['strict']==(B>0)
 assert F(r['weighted_logical_neg_lower'])==B*B and F(r['success_lower'])==2*B*B
 assert r['positive_bonds']==-(-256*B.numerator//B.denominator)
print('all 11 exact ground/thermal endpoints and 128-bond count PASS')
# Mixed-state NPT marginal but correlated-copy failure
p= S.Matrix([0,1,1,0])*S.Matrix([[0,1,1,0]])/2
vac=S.diag(1,0,0,0);m=(p+vac)/2
assert m[1,2]**2>m[0,0]*m[3,3]
Q=(S.kronecker_product(p,vac)+S.kronecker_product(vac,p))/2
# each pure branch total particle count1; filter demands2
assert all(Q[i,i]==0 for i in range(16)if i.bit_count()==2)
print('correlated identical-marginal counterexample PASS')
