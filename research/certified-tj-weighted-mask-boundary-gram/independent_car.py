from itertools import combinations,product
from collections import defaultdict
from fractions import Fraction as F
def test(X,Y,h,a,b,k):
 N=X*Y;n=(N-h)//2;assert h+2*n==N
 def holes(s):return sum(1<<i for i in range(N)if (s>>(2*i)&3)==0)
 edges=set()
 for x,y in product(range(X),range(Y)):
  i=x+X*y
  for xx,yy in [((x+1)%X,y),(x,(y+1)%Y)]:
   j=xx+X*yy
   if j!=i:edges.add(tuple(sorted((i,j))))
 wins={sum(1<<((x+u)%X+X*((y+v)%Y))for u,v in product(range(w),range(z)))for w,z in {(a,b),(b,a)}if w<=X and z<=Y for x,y in product(range(X),range(Y))}
 P={sum(1<<i for i in iset)for iset in combinations(range(N),h)}
 P={m for m in P if any((m&w).bit_count()>=k for w in wins)}
 weights={m:1+(m*m+3*m+7)%23 for m in P}
 Q=defaultdict(set)
 for m in P:
  for i,j in edges:
   if ((m>>i)^(m>>j))&1:
    t=m^(1<<i)^(1<<j)
    if t not in P:Q[t].add(m)
 G=defaultdict(int)
 for t,ms in Q.items():
  z=sum(weights[m]for m in ms)
  for m in ms:G[m]+=z
 fullP={}
 for m in P:
  occ=[i for i in range(N)if not(m>>i)&1]
  for U in combinations(occ,n):
   up=set(U);s=sum(1<<(2*i+int(i not in up))for i in occ);assert holes(s)==m
   fullP[s]=m
 fullQ=defaultdict(dict)
 signs=set()
 for s,m in fullP.items():
  for i,j in edges:
   for dst,src in [(i,j),(j,i)]:
    if (s>>(2*dst))&3:continue
    occ=(s>>(2*src))&3
    if occ==0:continue
    assert occ in (1,2)
    p=2*src+int(occ==2);q=2*dst+int(occ==2)
    t=s^(1<<p)^(1<<q);y=holes(t)
    if y in P:continue
    lo,hi=sorted((p,q));amp=-(-1)**((s&((1<<hi)-(1<<(lo+1)))).bit_count())
    assert s not in fullQ[t]
    fullQ[t][s]=amp;signs.add(amp)
 GG=defaultdict(int);seen=defaultdict(int)
 from math import comb
 for t,ss in fullQ.items():
  y=holes(t);assert {fullP[s]for s in ss}==Q[y] and len(ss)==len(Q[y])
  seen[y]+=1;z=sum(weights[fullP[s]]*abs(c)for s,c in ss.items())
  for s,c in ss.items():GG[s]+=z*abs(c)
 assert set(seen)==set(Q) and set(seen.values())=={comb(N-h,n)}
 assert all(GG[s]==G[m]for s,m in fullP.items()) and signs=={-1,1}
 print(X,Y,h,len(P),len(Q),len(fullP),len(fullQ),'site-major signed CAR lift PASS',max(F(G[m],weights[m])for m in P))
for arg in [(3,3,3,1,3,3),(3,3,3,2,2,3),(4,3,2,1,2,2),(4,4,2,1,2,2)][:3]:test(*arg)
