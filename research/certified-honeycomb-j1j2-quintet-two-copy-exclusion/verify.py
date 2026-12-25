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
 for k in range(1,5):sets={S|{x}for S in sets for v in S for x in adj[v]if x not in S}
 out=set();edges=list(combinations(range(5),2))
 for S in sets:
  t=tuple(S);out.add(min(tuple(adj[t[p[i]]].get(t[p[j]],0)for i,j in edges)for p in permutations(range(5))))
 return sorted(out),len(sets)
p,n=patterns(12);assert len(p)==48 and n==9850;assert all(patterns(L)==(p,n)for L in(11,15))
print('PASS exact 48 connected quintet classes, 9850 rooted sets, independent tori 11/12/15',flush=True)
# Hamiltonian Q2 expectation on psi⊗psi is local quartic F_C. All spins physical 1/2.
# H_j weight internal local cluster divided by 2 on each copy, and -B_ij cross coupling.
def matrix(J,pat,target):
 c=(3*J+1/(4*J))/2;A=[[F(0)for _ in range(5)]for _ in range(5)];bonds=[]
 for(i,j),k in zip(combinations(range(5),2),pat):
  w=(F(0),F(1),J)[k];A[i][j]=A[j][i]=w
  if w:bonds.extend([(i,j,w/2),(i+5,j+5,w/2)])
 B=[[(c if i==j else A[i][j]/2)for j in range(5)]for i in range(5)]
 for i,j in product(range(5),repeat=2):
  if B[i][j]:bonds.append((i,j+5,-B[i][j]))
 den=lcm(target.denominator,*(4*w.denominator for i,j,w in bonds))
 # Direct Pauli zz and flip construction, independently compare spin permutation identity.
 H=np.zeros((1024,1024),np.int64);P=np.zeros_like(H);ss=np.arange(1024,dtype=np.int64)
 bound=sum(3*abs(int(w*den/4))for i,j,w in bonds)+abs(int(target*den));assert bound<2**62
 for i,j,w in bonds:
  a=w*den/4;assert a.denominator==1;a=int(a)
  f=((ss>>i)^(ss>>j))&1
  H[ss,ss]+=a*(1-2*f);idx=np.flatnonzero(f);H[idx^(1<<i)^(1<<j),idx]+=2*a
  P[ss,ss]-=a;t=ss^(f*((1<<i)|(1<<j)));P[t,ss]+=2*a
 H[ss,ss]-=int(target*den);P[ss,ss]-=int(target*den)
 assert np.array_equal(H,P)and np.array_equal(H,H.T)
 swap=((ss&31)<<5)|(ss>>5);assert np.array_equal(H[np.ix_(swap,swap)],H)
 mag=np.array([int(s).bit_count()for s in ss]);assert np.all(H[mag[:,None]!=mag[None,:]]==0)
 return H,den
def bareiss(M):
 A=[[int(x)for x in r]for r in M];n=len(A);prev=1;out=[]
 for k in range(n):
  pivot=A[k][k];assert pivot>0
  out.append(pivot)
  for i in range(k+1,n):
   a=A[i][k]
   for j in range(i,n):
    b=pivot*A[i][j]-a*A[k][j];assert b%prev==0;v=b//prev;A[i][j]=A[j][i]=v
  prev=pivot
 return out
# exact symmetric orbit basis e_p⊗e_q + e_q⊗e_p if distinct, one vector if p=q. Unnormalized congruence.
sectors={k:[]for k in range(11)}
for p0 in range(32):
 for q in range(p0,32):
  x=p0|(q<<5);y=q|(p0<<5);sectors[p0.bit_count()+q.bit_count()].append([x]if x==y else[x,y])
assert sum(map(len,sectors.values()))==528
target=F(-2) # -13/32 per physical site for connected quintets, stronger than -0.41.
allrows=[]
for J in(F(1,4),F(3,10)):
 for pat in p:
  H,den=matrix(J,pat,target);n=0;dig=hashlib.sha256();mins=[]
  for k,orbits in [(5,sectors[5])]:
   # directly sum all one or two orbit-component entries, no approximate sqrt.
   M=np.array([[sum(int(H[a,b])for a in x for b in y)for y in orbits]for x in orbits],dtype=np.int64)
   assert np.array_equal(M,M.T);v=bareiss(M);assert len(v)==len(orbits);n+=len(v)
   dig.update((','.join(map(str,v))+'\n').encode());mins.append(min(v))
  assert n==len(sectors[5])
  row=dict(J=str(J),pattern=list(pat),integer_scale=den,sector_dims=[len(x)for x in sectors.values()],positive_pivots=n,min_pivot=str(min(mins)),pivot_digest=dig.hexdigest())
  allrows.append(row);print('PASS',str(J),pat,'pivots',n,'digest',row['pivot_digest'],flush=True)
print('ALL_PASS',len(allrows),'pivots',sum(r['positive_pivots']for r in allrows),'target',str(target/5),flush=True)
for J,U,L in[(F(1,4),F(-426719952,10**9),F(-45598185,10**8)),(F(3,10),F(-416295983,10**9),F(-4523,10**4))]:
 l=F(-13,32);assert U<l;print('CLASS',J,'floor',l,'gap',l-U,'outside fraction',(l-U)/(l-L),flush=True)
print('RECEIPT',json.dumps(allrows,separators=(',',':')),flush=True)
