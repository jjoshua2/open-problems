from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict,Counter
from math import comb
def sqmin(n,b):
 q,r=divmod(b,n);return (n-r)*q*q+r*(q+1)**2
def bound(V,f,r,d):
 assert 0<f<V and d>=2 and r>=1
 vals=[]
 for b in range((d*f)%2,d*min(f,V-f)+1,2):
  S=2*d*b-sqmin(f,b)-sqmin(V-f,b);m=2*(d-1)
  assert 0<=S<=m*b
  q,z=divmod(S,m)
  vals.append((2*b+2*(q*r**(d-1)+(b-q-(z!=0))*r**(-(d-1))+(r**(z-(d-1))if z else 0)),b))
 return max(vals)
def literal(X,Y,f,event,r):
 V=X*Y;mask=(1<<V)-1
 # literal unordered adjacency by periodic distance, no doubled wraps
 edge=[(i,j)for i,j in combinations(range(V),2)if min(abs(i%X-j%X),X-abs(i%X-j%X))+min(abs(i//X-j//X),Y-abs(i//X-j//X))==1]
 d=4;assert len(edge)==2*V and all(sum(v in e for e in edge)==d for v in range(V))
 C=[sum(1<<i for i in p)for p in combinations(range(V),f)]
 assert len(C)==comb(V,f)
 P={a|(a if event=="Df"else mask^a)<<V:a for a in C}
 assert len(P)==len(C)
 def pop(s): return ((s&mask).bit_count(),(s>>V).bit_count())
 assert all(pop(s)==(f,f)for s in P)
 def cross(a):return sum(((a>>i)^(a>>j))&1 for i,j in edge)
 def sign(s,i):return (-1)**((s&((1<<i)-1)).bit_count())
 Q=defaultdict(dict);counts={}
 # direct literal full spinful hopping, no expected mask assumption until afterward
 for p,a in P.items():
  n=0;bs=cross(a)
  for i,j in edge:
   for shift in (0,V):
    for x,y in ((i+shift,j+shift),(j+shift,i+shift)):
     if (p>>x)&1 and not (p>>y)&1:
      z=p^(1<<x);amp=-sign(p,x)*sign(z,y);q=z^(1<<y)
      assert q not in P and p not in Q[q]
      assert q not in P and pop(q)==(f,f)
      assert abs(amp)==1;Q[q][p]=amp;n+=1
  assert n==2*bs
  counts[p]=bs
 assert all(len(row)==2 for row in Q.values())
 # compute Gram action for unit and positive rational weights; direct Q accumulation.
 # Scale r^{b/2} to exact integer via common denominator and integer exponent.
 a,b=r.numerator,r.denominator;maxcut=4*min(f,V-f)//2
 W={p:a**(k//2)*b**(maxcut-k//2)for p,k in counts.items()}
 GW=defaultdict(int);G1=defaultdict(int);swaps=defaultdict(Counter)
 for q,row in Q.items():
  A,B=list(row);ma,mb=P[A],P[B];diff=ma^mb
  assert diff.bit_count()==2 and tuple(i for i in range(V)if diff>>i&1)in edge
  for p in row:
   GW[p]+=sum(W[x]for x in row);G1[p]+=len(row);other=B if p==A else A
   swaps[p][other]+=1
 assert all(G1[p]==4*counts[p] for p in P)
 assert all(len(swaps[p])==counts[p] and set(swaps[p].values())=={2} for p in P)
 # actual per-configuration combinatorial Δb / S identity independently
 for p,mask0 in P.items():
  ks=[sum((v in e) and (((mask0>>e[0])^(mask0>>e[1]))&1)for e in edge)for v in range(V)]
  b0=counts[p];s1=sum(k*(d-k)for k in ks)
  assert s1<=2*d*b0-sqmin(f,b0)-sqmin(V-f,b0)
  S=0
  for q in swaps[p]:
   delta=counts[q]-b0
   assert delta%2==0 and -(d-1)<=delta//2<=d-1
   S+=delta//2+d-1
  assert S==s1
 max1=max(G1.values());maxW=max(F(GW[p],W[p])for p in P)
 B,k=bound(V,f,r,d)
 assert maxW<=B and max1<=4*d*min(f,V-f)
 print("heldout",X,Y,f,event,"P",len(P),"Q",len(Q),"old theoretical",4*d*min(f,V-f),"actual row",max1,"actual weighted",str(maxW),"certificate",str(B),flush=True)
 return B,max1,maxW
for args in ((3,4,1,"Df",F(1)),(3,4,5,"Df",F(5,4)),(3,4,6,"Df",F(5,4)),(3,4,6,"D0",F(5,4)),(4,4,5,"Df",F(5,4)),(4,4,8,"Df",F(5,4)),(4,4,8,"D0",F(5,4))):
 literal(*args)
