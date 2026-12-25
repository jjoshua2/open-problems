from fractions import Fraction as F
from itertools import product, combinations
from math import comb, factorial
import sympy as sp

import json
U=F(-305319811,200000000)
L=F(-4089,2500)
MU=4*(U+2);ML=4*(L+2)
# Literal checkerboard, crossed squares at x+y even; all six edges counted once.
for X,Y in ((4,4),(6,8),(8,12),(10,6)):
 sites=set(product(range(X),range(Y)))
 tetra={ (x,y):frozenset(((x,y),((x+1)%X,y),(x,(y+1)%Y),((x+1)%X,(y+1)%Y))) for x,y in sites if (x+y)%2==0}
 incidence={p:[] for p in sites}
 edges=[]
 for t,g in tetra.items():
  for p in g:incidence[p].append(t)
  edges+=list(map(frozenset,combinations(g,2)))
 assert len(edges)==len(set(edges))==3*X*Y
 assert all(len(v)==2 for v in incidence.values())
 pairs=[frozenset(v) for v in incidence.values()]
 assert len(set(pairs))==len(sites)
 assert all(len(tetra[a]&tetra[b])==1 for a,b in map(tuple,pairs))
 assert all(sum(t in p for p in pairs)==4 for t in tetra)
 # Two-center color by x parity; disjoint tetra each cover all sites.
 for r in [0,1]:
  assert sorted(p for (x,y),g in tetra.items() if x%2==r for p in g)==sorted(sites)
print('geometry PASS')
def mat(a,b):
 js=[1,a,b];basis=[ks for ks in product(*(range(2*j+1) for j in js)) if sum(ks)==sum(js)]
 n=len(basis);ind={k:i for i,k in enumerate(basis)}
 G=sp.diag(*(__import__('math').prod(comb(2*j,k)for j,k in zip(js,ks)) for ks in basis))
 def cas(p,q):
  H=sp.zeros(n)
  for i,ks in enumerate(basis):
   j,k=js[p],js[q];mp,mq=ks[p]-j,ks[q]-k
   H[i,i]=j*(j+1)+k*(k+1)+2*mp*mq
   for r,s in ((p,q),(q,p)):
    if ks[r]<2*js[r] and ks[s]>0:
     a0=list(ks);a0[r]+=1;a0[s]-=1
     H[ind[tuple(a0)],i]=(ks[r]+1)*(2*js[s]-ks[s]+1)
  assert G*H==H.T*G
  return H
 def proj(C,a):
  ss=list(range(abs(a-1),a+2)); P=[]
  for s in range(5):
   A=sp.eye(n) if s in ss else sp.zeros(n)
   if s in ss:
    for t in ss:
     if t!=s:A=A*(C-t*(t+1)*sp.eye(n))/(s*(s+1)-t*(t+1))
   assert A*A==A and G*A==A.T*G
   P.append(A)
  assert sum(P,sp.zeros(n))==sp.eye(n)
  assert sum((s*(s+1)*P[s] for s in range(5)),sp.zeros(n))==C
  return P
 A,B=cas(0,1),cas(0,2);P,Q=proj(A,a),proj(B,b)
 # direct sum of integer total spin spaces, each contains Mz0.
 return G,A+B,[P[s]+Q[s] for s in range(5)]
blocks={(a,b):mat(a,b)for a in range(4)for b in range(a,4)}
print('sectors',[(k,G.rows)for k,(G,C,P)in blocks.items()])

def rat(q):return sp.Rational(q.numerator,q.denominator)
def cert(weights,lam,c):
 smallest=None
 zeros=0
 for k,(G,C,P) in blocks.items():
  n=G.rows
  A=G*(rat(c)*sp.eye(n)+rat(lam)*C-sum((w*p for w,p in zip(weights,P)),sp.zeros(n)))
  assert A==A.T
  # Exact Schur PSD, pivots zero require entire active row zero.
  A=[[F(x) for x in row]for row in A.tolist()]
  for j in range(n):
   d=A[j][j];assert d>=0,(weights,lam,c,k,j,d)
   if d==0:
    assert all(A[j][i]==0 for i in range(j+1,n))
    zeros+=1;continue
   if smallest is None or d<smallest:smallest=d
   for i in range(j+1,n):
    for l in range(i,n):
     A[i][l]-=A[j][i]*A[j][l]/d
     A[l][i]=A[i][l]
 return {'positive_min_pivot':str(smallest),'zero_pivots':zeros}
def low(x,S=10**12):return F(x.numerator*S//x.denominator,S)
def up(x,S=10**12):return -low(-x,S)
# Prior exact two-site witness (proof.tar.gz original transfer) and selected new rationals
GTEST=[
 ('old p1 lower',(0,-1,0,0,0),F(157,2000),F(-381769,1000000)),
 ('p0 upper',(1,0,0,0,0),F(0),F(4,3)),
 ('p0 lower',(-1,0,0,0,0),F(1,2),F(-2)),
 ('p1 upper',(0,1,0,0,0),F(1,2),F(0)),
 ('p1 lower',(0,-1,0,0,0),F('0.137591'),F('-0.623040249')),
 ('p2 upper',(0,0,1,0,0),F('0.21253'),F('-0.207678819')),
 ('p3 upper',(0,0,0,1,0),F(11,120),F(-11,60)),
 ('p4 upper',(0,0,0,0,1),F(1,19),F(-2,19)),
 ('p2+ upper',(0,0,1,1,1),F('0.21253'),F('-0.207678819')),
 ('p0+p1 lower',(-1,-1,0,0,0),F('0.21253'),F('-2.207678819')),
]
results={'MU':str(MU),'ML':str(ML),'ground':[],'temperature':[]}
for name,w,l,c in GTEST:
 res=cert(w,l,c)
 v=up(c/2+l*MU)
 results['ground'].append(dict(name=name,w=w,lam=str(l),c=str(c),upper=str(v),certificate=res))
 print(name,'linear-functional upper',v,float(v),flush=True)
# TDL Gibbs upper energy from S<=1/4 avg tetra entropy and variational F<=U.
# spin1^4 multiplet multiplicities from repeated Clebsch-Gordan recoupling.
m={0:1}
for _ in range(4):
 n={}
 for a,k in m.items():
  for b in range(abs(a-1),a+2):n[b]=n.get(b,0)+k
 m=n
D=[m[s]*(2*s+1) for s in range(5)]
assert D==[3,18,30,21,9] and sum(D)==81
def expnegup(y):
 assert y>=0
 return 1/sum(y**k/factorial(k) for k in range(80))
def lnup_unit(x):
 assert 1<=x<=2
 z=(x-1)/(x+1)
 S=sum(2*z**(2*j+1)/(2*j+1)for j in range(40))
 return S+2*z**81/(81*(1-z*z))
def lnup(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 return lnup_unit(x)+k*lnup_unit(F(2))
TTEST=[
 ('.025','.518','.119874','-.554454290'),
 ('.05','.494','.102894','-.485793187'),
 ('.075','.471','.086445','-.416371134'),
 ('.1','.449','.070341','-.345490607'),
 ('.125','.428','.054411','-.272428750'),
 ('.15','.408','.038487','-.196386915'),
 ('.175','.389','.022397','-.116454228'),
 ('.2','.371','.005955','-.031549325'),
 ('.205','.367','.002606','-.013858375'),
 ('.208','.365','.000585','-.003117970'),
]
for ts,bs,ls,cs in TTEST:
 t,b,l,c=map(F,(ts,bs,ls,cs))
 assert t*b<1
 zup=up(sum(d*expnegup(b*s*(s+1))for s,d in enumerate(D)),10**20)
 lup=up(lnup(zup),10**15)
 mu=up((MU+t*lup)/(1-t*b),10**12)
 res=cert((0,-1,0,0,0),l,c)
 p1=low(-c/2-l*mu);assert p1>0
 # old simple entropy comparator and previous p1 witness on new energy; both only sufficient bounds.
 mu0=up(MU+4*t*lnup(F(3)),10**12)
 basep=low(-c/2-l*mu0)
 # contrast reference source old witness at same tighter thermal mu 
 oldp=low(F(381769,2000000)-F(157,2000)*mu)
 r=dict(T=str(t),beta=str(b),logZ_upper=str(lup),mu_upper=str(mu),lambda_=str(l),c=str(c),p1_lower=str(p1),simple_samewitness_lower=str(max(F(0),basep)),old_witness_lower=str(max(F(0),oldp)),certificate=res)
 results['temperature'].append(r)
 print('T <=',t,'mu <=',float(mu),'p1 >=',p1,float(p1),flush=True)
# Explicit nonwin: even optimized local entropy upper via fixed rational beta .365 at .209
t,b=F('.209'),F('.365')
Z=up(sum(d*expnegup(b*s*(s+1))for s,d in enumerate(D)),10**20)
mu=up((MU+t*up(lnup(Z),10**15))/(1-t*b),10**12)
results['screen_nonwin']={'T':str(t),'beta':str(b),'mu_upper':str(mu),'note':'numeric upper-envelope optimizer yielded no strict p1 certificate; not impossibility'}
print('RESULT',json.dumps(results,separators=(',',':')))
