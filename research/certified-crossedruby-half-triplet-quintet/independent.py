"""Alternate full literal 9-/7-spin magnetization basis; exact swap Casimirs, integer Bareiss PSD, geometry and entropy."""
from itertools import combinations,product
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import gcd,lcm,comb,factorial
import numpy as np,json,subprocess,hashlib,pathlib
D=json.load(open('results.json'));T=json.load(open('thermal-results.json'))
for n,sha in (line.strip('- \n').split(': ') for line in open('manifest.md') if line.startswith('- ')):
 s=pathlib.Path(n).read_bytes();assert hashlib.sha1(b'blob '+str(len(s)).encode()+b'\0'+s).hexdigest()==sha,(n,sha)
print('all12 frozen SHA match',flush=True)
def spin_ops(n,tiles):
 # No composite-spin projection. Literal spin-up masks with Mz=+1/2; SU2 scalar spans every irrep.
 B=[sum(1<<i for i in z) for z in combinations(range(n-1,-1,-1),(n+1)//2)]
 idx={b:i for i,b in enumerate(B)};I=np.eye(len(B),dtype=np.int64)
 CS=I*0;PS=[I*0 for _ in range(3)]
 for tile in tiles:
  # For four spin halves, S_tot^2 equals sum of the six pair swaps exactly.
  C=I*0
  for b,i in idx.items():
   for r,s in combinations(tile,2):
    a=b^((1<<r)|(1<<s)) if ((b>>r)^(b>>s))&1 else b
    C[idx[a],i]+=1
  assert np.array_equal(C,C.T) and np.all(C.sum(axis=1)==6)
  # All integer products bounded by coefficient row norms, <24*24*6^2.
  P=[2*((C-2*I)@(C-6*I)),3*(C@(6*I-C)),C@(C-2*I)]
  assert np.array_equal(sum(P),24*I)
  assert np.array_equal(2*P[1]+6*P[2],24*C)
  for s,p in enumerate(P):assert np.array_equal(p,p.T) and np.array_equal(p@p,24*p) and np.array_equal(C@p,s*(s+1)*p)
  CS+=C
  for s,p in enumerate(P):PS[s]+=p
 return CS,PS
tri=spin_ops(9,[(0,1,3,4),(1,2,5,6),(2,0,7,8)])
pair=spin_ops(7,[(0,1,2,3),(0,4,5,6)])
def bareiss(A):
 # Integer Schur complement scaled by previous positive pivot; skip exact zero rows.
 assert np.array_equal(A,A.T)
 A=[list(map(int,r))for r in A];d=1;zeros=0;m=0;n=len(A)
 for k in range(n):
  p=A[k][k];assert p>=0,(k,p)
  if p==0:
   assert not any(A[k][k+1:]);zeros+=1;continue
  m=max(m,p.bit_length())
  for i in range(k+1,n):
   for j in range(i,n):
    x,r=divmod(p*A[i][j]-A[k][i]*A[k][j],d);assert not r
    A[i][j]=A[j][i]=x
  d=p
 return zeros,m
rows=[]
for v in D['rows']:
 n=v['n'];cs,ps=tri if n==3 else pair;dim=len(cs)
 c,l=F(v['c']),F(v['lambda_']);w=list(map(F,v['w']))
 den=lcm(c.denominator,l.denominator,*(24*x.denominator for x in w))
 coeff=[int(den*c),int(den*l)]+[int(-den*x/24)for x in w]
 A=coeff[0]*np.eye(dim,dtype=np.int64)+coeff[1]*cs+sum(z*p for z,p in zip(coeff[2:],ps))
 assert max(abs(z)for z in coeff)*dim*24*6*n<2**63
 z,bits=bareiss(A)
 # Compare nullity with multiplicities of sorted composite-spin blocks.
 from math import prod
 def mult(k):
  return factorial(n)//prod(factorial(q)for q in Counter(k).values())*(1 if n==3 else prod(2 if a==0 else 1 for a in k))
 assert sum(mult(x['sector'])*x['zero_pivots']for x in v['cert'])==z
 expected=c/n+l*F(D['MU'] if l>=0 else D['ML']);up=F(v['ground_upper'])
 assert expected<=up<expected+F(1,10**12)
 rows.append((v['name'],dim,z,bits));print('literal PSD',rows[-1],flush=True)
z,_=bareiss(tri[1][1]);assert z==1
# Local no-quintet counterexample analytic: three disjoint outer singlets and total core spin 1/2.
# Csum = S_core^2 + 3*3/4 =3 while every local outer resultant=0 -> no S=2.
print('literal full triangle P1sum kernel rank defect',z,flush=True)
# Independent geometry: center-graph bonds on triangular lattice and elementary faces, not spin four-clique search.
dirs=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
for X,Y in [(4,4),(6,8),(10,6),(12,8),(18,12),(24,20),(22,17)]:
 R=list(product(range(X),range(Y)));N=6*len(R)
 def nbr(p,k):return ((p[0]+dirs[k][0])%X,(p[1]+dirs[k][1])%Y)
 def tet(p,k):return frozenset(((p,k),(p,(k+1)%6),(nbr(p,k),(k+3)%6),(nbr(p,k),(k+4)%6)))
 tetset={tet(p,k)for p in R for k in range(3)};assert len(tetset)==N//2
 bonds=Counter(tuple(sorted((a,b)))for t in tetset for a,b in combinations(t,2));assert len(bonds)==3*N and set(bonds.values())=={1}
 triangles=set()
 for p in R:
  for k in range(6):
   q=nbr(p,k);r=nbr(p,(k+1)%6)
   j=next(j for j in range(6)if nbr(q,j)==r)
   tri0=frozenset((tet(p,k),tet(p,(k+1)%6),tet(q,j)));assert len(tri0)==3
   assert all(len(a&b)==1 for a,b in combinations(tri0,2))
   assert len(set().union(*tri0))==9
   triangles.add(tri0)
 assert len(triangles)==N//3 and Counter(t for a in triangles for t in a)=={t:2 for t in tetset}
 inc=Counter(s for t in tetset for s in t);assert len(inc)==N and set(inc.values())=={2}
 # Prove list of triangle motifs exhaustive, not necessary for cover but useful census.
 adj=defaultdict(set)
 for a,b in bonds:
  adj[a].add(b);adj[b].add(a)
 assert all(len(v)==6 for v in adj.values())
 # offsets from audited 144-spin tile.
 if X%6==0 and Y%4==0 and X>=12 and Y>=8:
  O=[(0,0),(0,-1),(1,-1),(1,-1),(1,0),(0,0)]
  def own(v):
   (x,y),k=v;dx,dy=O[k];return ((x-dx)%X//6,(y-dy)%Y//4)
  counts=Counter(own(v)for v in inc);inside=Counter();outside=Counter()
  for a,b in bonds:
   u,v=own(a),own(b)
   if u==v:inside[u]+=1
   else:outside[u]+=1;outside[v]+=1
  assert set(counts.values())=={144} and set(inside.values())=={392} and set(outside.values())=={80}
 print('independent elementary-face geometry',X,Y,N,len(tetset),len(triangles),flush=True)
# Alternative entropy arithmetic: exp(-x) upper via longer positive inverse Taylor sum,
# logarithm via log(1+u)=2 atanh(u/(2+u)), power-two scaling and geometric remainder.
def expup(x):
 return 1/sum((x**n/F(factorial(n))for n in range(120)),F(0))
def log12(x):
 assert 1<=x<=2;z=(x-1)/(x+1);k=80
 return 2*sum((z**(2*i+1)/F(2*i+1)for i in range(k)),F(0))+2*z**(2*k+1)/((2*k+1)*(1-z*z))
def logup(x):
 k=0
 while x>2:x/=2;k+=1
 return log12(x)+k*log12(F(2))
def p1(mu):return max(F(7,18)-mu/12,F('1.0038433')/3-F('.059')*mu)
def p2(mu):return min(mu/6,7*mu/36-F(7,54))
# SU2 multiplicities from Mz dimensions difference: 4 spins, d_s=(2s+1)(comb(4,2+s)-comb(4,3+s)).
dims=[(2*s+1)*(comb(4,2+s)-(comb(4,3+s) if 3+s<=4 else 0)) for s in range(3)]
assert dims==[2,9,5]
MU=F(D['MU'])
for v in T['rows']:
 t,b=F(v['T']),F(v['b']);z=sum(d*expup(b*s*(s+1))for s,d in enumerate(dims))
 # Limit rational size before log; direction certified.
 S=10**28;z=-F((-z).numerator*S//(-z).denominator,S);logz=logup(z)
 assert logz<=F(v['logZ_upper'])
 mu=min(F(3),(MU+t*logz)/(1-t*b));m=F(v['mu_upper'])
 assert mu<=m and F(v['p1_lower'])<=p1(m) and p2(m)<=F(v['p2_upper'])
 assert F(v['p1_pair_comparator'])<=F(9,32)-m/16
 dm=min(F(3),MU+4*t*logup(F(2)));assert F(v['p1_dimension_only'])<=p1(dm)
 print('thermal',t,'mu<=',m,'p1>=',v['p1_lower'],'p2<=',v['p2_upper'],flush=True)
assert F(T['uniform_p1'])<=p1(F(3)) and F(T['uniform_p2'])>=p2(F(3))
print('ALL independent literal PSD + geometry + thermal PASS',flush=True)
