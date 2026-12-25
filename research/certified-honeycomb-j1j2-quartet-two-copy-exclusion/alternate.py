from itertools import combinations,permutations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import lcm
import numpy as np,hashlib,json
assert __debug__
# actual honeycomb NN/NNN weighted graph enumeration within distance-three primitive-cell radius.
def graph(L):
 adj=defaultdict(dict)
 for x,y in product(range(L),repeat=2):
  for dx,dy in[(0,0),(-1,0),(0,-1)]:
   a=(x,y,0);b=((x+dx)%L,(y+dy)%L,1);adj[a][b]=adj[b][a]=1
  for s in (0,1):
   for dx,dy in [(1,0),(0,1),(1,-1)]:
    a=(x,y,s);b=((x+dx)%L,(y+dy)%L,s);adj[a][b]=adj[b][a]=2
 return adj
def patterns(L):
 adj=graph(L);sets={frozenset([(0,0,0)]),frozenset([(0,0,1)])}
 for k in range(1,4):sets={S|{x}for S in sets for v in S for x in adj[v]if x not in S}
 out=set();edges=list(combinations(range(4),2))
 for S in sets:
  t=tuple(S);out.add(min(tuple(adj[t[p[i]]].get(t[p[j]],0)for i,j in edges)for p in permutations(range(4))))
 return sorted(out),len(sets)
p,n=patterns(12);assert len(p)==15 and n==1194;assert all(patterns(L)==(p,n)for L in(11,15))
print('PASS exact 15 connected quartet classes, 1194 rooted sets, independent tori 11/12/15',flush=True)
# Hamiltonian Q2 expectation on psi⊗psi is local quartic F_C. All spins physical 1/2.
# H_j weight internal local cluster divided by 2 on each copy, and -B_ij cross coupling.

from functools import lru_cache
from math import isqrt
from itertools import combinations
I=np.eye(2,dtype=np.int64);X=np.array([[0,1],[1,0]],np.int64);Y=np.array([[0,-1],[1,0]],np.int64);Z=np.diag(np.array([1,-1],np.int64))
def kp(ops):
 a=np.ones((1,1),np.int64)
 for o in ops:a=np.kron(a,o)
 return a
@lru_cache(None)
def local(i,k):
 # least significant bit site i, exact real iY convention (physical sigma_y=iY)
 return kp([(X,Y,Z)[k] if j==i else I for j in range(3,-1,-1)])
@lru_cache(None)
def dotspin(i,j):
 return local(i,0)@local(j,0)-local(i,1)@local(j,1)+local(i,2)@local(j,2)
D16=np.eye(16,dtype=np.int64)
def matrix(J,pat,target):
 c=(3*J+1/(4*J))/2;A=[[F(0)for _ in range(4)]for _ in range(4)]
 for(i,j),k in zip(combinations(range(4),2),pat):A[i][j]=A[j][i]=(F(0),F(1),J)[k]
 B=[[(c if i==j else A[i][j]/2)for j in range(4)]for i in range(4)]
 den=lcm(target.denominator,*(8*A[i][j].denominator for i,j in combinations(range(4),2)),*(4*B[i][j].denominator for i,j in product(range(4),repeat=2)))
 Hlocal=sum(int(den*A[i][j]/4)*dotspin(i,j)for i,j in combinations(range(4),2))
 # direct tensor products of exact local Pauli matrices, no bit-swap assembly.
 H=(np.kron(D16,Hlocal)+np.kron(Hlocal,D16))//2
 assert np.array_equal(2*H,np.kron(D16,Hlocal)+np.kron(Hlocal,D16))
 for i,j in product(range(4),repeat=2):
  v=np.kron(local(j,0),local(i,0))-np.kron(local(j,1),local(i,1))+np.kron(local(j,2),local(i,2))
  H-=int(den*B[i][j]/4)*v
 H-=int(den*target)*np.eye(256,dtype=np.int64)
 # Independently check expectation identity with one non-real pure state; all arithmetic exact.
 a=np.array([((3*i+1)%11)-5 for i in range(16)],np.int64);b=np.array([((7*i+2)%13)-6 for i in range(16)],np.int64)
 D=int(a@a+b@b);ma=[[F(int(a@local(i,k)@a+b@local(i,k)@b),2*D)if k!=1 else F(-2*int(a@local(i,k)@b),2*D)for k in range(3)]for i in range(4)]
 e=F(int(a@Hlocal@a+b@Hlocal@b),den*D);val=e-sum(B[i][j]*ma[i][k]*ma[j][k]for i,j,k in product(range(4),range(4),range(3)))-target
 c0=np.kron(a,a)-np.kron(b,b);d0=np.kron(a,b)+np.kron(b,a);e2=F(int(c0@H@c0+d0@H@d0),D*D*den);assert e2==val
 assert np.array_equal(H,H.T)
 return H,den
def bareiss(M):
 # independent rational elimination; positive pivots (not fraction-free determinant recurrences)
 A=[[F(int(x))for x in row]for row in M];n=len(A);pivs=[]
 for k in range(n):
  p=A[k][k];assert p>0;pivs.append(p)
  for i in range(k+1,n):
   a=A[i][k]/p
   for j in range(i,n):A[i][j]=A[j][i]=A[i][j]-a*A[k][j]
 return pivs
# exact symmetric orbit basis e_p⊗e_q + e_q⊗e_p if distinct, one vector if p=q. Unnormalized congruence.
sectors={k:[]for k in range(9)}
for p0 in range(16):
 for q in range(p0,16):
  x=p0|(q<<4);y=q|(p0<<4);sectors[p0.bit_count()+q.bit_count()].append([x]if x==y else[x,y])
assert sum(map(len,sectors.values()))==136
target=F(-13,8) # -13/32 per physical site for all quartets, stronger than -0.41.
allrows=[]
for J in(F(1,4),F(3,10)):
 for pat in p:
  H,den=matrix(J,pat,target);n=0;dig=hashlib.sha256();mins=[]
  for k,orbits in sectors.items():
   # directly sum all one or two orbit-component entries, no approximate sqrt.
   M=np.array([[sum(int(H[a,b])for a in x for b in y)for y in orbits]for x in orbits],dtype=np.int64)
   assert np.array_equal(M,M.T);v=bareiss(M);assert len(v)==len(orbits);n+=len(v)
   dig.update((','.join(map(str,v))+'\n').encode());mins.append(min(v))
  assert n==136
  row=dict(J=str(J),pattern=list(pat),integer_scale=den,sector_dims=[len(x)for x in sectors.values()],positive_pivots=n,min_pivot=str(min(mins)),pivot_digest=dig.hexdigest())
  allrows.append(row);print('PASS',str(J),pat,'pivots',n,'digest',row['pivot_digest'],flush=True)
print('ALL_PASS',len(allrows),'pivots',sum(r['positive_pivots']for r in allrows),'target',str(target/4),flush=True)
for J,U,L in[(F(1,4),F(-426719952,10**9),F(-45598185,10**8)),(F(3,10),F(-416295983,10**9),F(-4523,10**4))]:
 l=target/4;assert U<l;print('CLASS',J,'floor',l,'gap',l-U,'outside fraction',(l-U)/(l-L),flush=True)
print('RECEIPT',json.dumps(allrows,separators=(',',':')),flush=True)
