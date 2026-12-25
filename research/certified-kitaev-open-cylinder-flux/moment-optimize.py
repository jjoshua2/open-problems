import numpy as np
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
from math import sqrt
def gauss_nodes(k):
 # infinite triangular A graph M: diagonal3, six neighbors
 steps=[(0,0,3),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1),(1,-1,1),(-1,1,1)]
 d={(0,0):1};m=[1]
 for t in range(1,2*k+1):
  nxt=defaultdict(int)
  for (x,y),v in d.items():
   for dx,dy,c in steps:nxt[x+dx,y+dy]+=c*v
  d=nxt;m.append(d[0,0])
 # roots of monic orthogonal polynomial
 H=np.array([[m[i+j]for j in range(k)]for i in range(k)],float);rhs=-np.array([m[k+i]for i in range(k)],float)
 c=np.linalg.solve(H,rhs)
 roots=sorted(np.roots(list(reversed(list(c)+[1]))))
 return [F(round(10000*sqrt(x)),10000)for x in roots]
def hermite(nodes):
 k=len(nodes);n=2*k;A=[]
 for s in nodes:
  x=s*s;A.append([x**j for j in range(n)]+[s]);A.append([0]+[j*x**(j-1)for j in range(1,n)]+[1/(2*s)])
 A=[[F(x)for x in row]for row in A]
 for j in range(n):
  i=next(i for i in range(j,n)if A[i][j]);A[i],A[j]=A[j],A[i];d=A[j][j];A[j]=[x/d for x in A[j]]
  for i in range(n):
   if i==j:continue
   d=A[i][j]
   if d:A[i]=[x-d*y for x,y in zip(A[i],A[j])]
 return [row[-1]for row in A]
def build(L,M,cyl):
 X=list(product(range(L),range(M)));n=len(X);ix={x:i for i,x in enumerate(X)}
 E=[]
 for i,(x,y)in enumerate(X):
  for dx,dy in ((0,0),(-1,0),(0,-1)):
   a,b=x+dx,y+dy
   if cyl:b%=M
   if (a,b)in ix:E.append((i,ix[a,b]))
 # tree gauge and cycle bits
 R=list(range(2*n));tree=[];extra=[]
 def root(i):
  while R[i]!=i:i=R[i]
  return i
 sign={}
 for i,j in E:
  a,b=root(i),root(n+j)
  if a!=b:R[a]=b;sign[i,j]=0
  else:sign[i,j]=1<<len(extra);extra.append((i,j))
 pla=[]
 for x,y in X:
  ac=[(x,y),(x-1,y+1),(x,y+1)];bc=[(x-1,y),(x-1,y+1),(x,y)]
  if cyl:ac=[(a,b%M)for a,b in ac];bc=[(a,b%M)for a,b in bc]
  if all(c in ix for c in ac+bc):
   A=[ix[c]for c in ac];B=[ix[c]for c in bc]
   cycle=0
   for t in range(3):cycle^=sign[A[t],B[t]]^sign[A[(t+1)%3],B[t]]
   pla.append(cycle)
 # add one independent winding bit on cylinder via arbitrary missing basis vector, not identified with physical loop
 basis={}
 def add(v,label):
  while v:
   k=v.bit_length()-1
   if k in basis:v^=basis[k][0];label^=basis[k][1]
   else:basis[k]=(v,label);return True
  return False
 for i,p in enumerate(pla):assert add(p,1<<i)
 assert len(extra)==len(pla)+int(cyl)
 for i in range(len(extra)):
  if len(basis)<len(extra):add(1<<i,1<<len(pla))
 assert len(basis)==len(extra)
 def convert(v):
  label=0
  while v:
   k=v.bit_length()-1;w,l=basis[k];v^=w;label^=l
  return label
 # triangular A graph M: all B columns, diagonal count and shared B edges. Sign gauge in tree variables.
 adj=[[]for _ in X];B=defaultdict(list)
 for i,j in E:B[j].append(i)
 acc=defaultdict(int)
 for j,A in B.items():
  for i in A:
   for k in A:acc[i,k,sign[i,j]^sign[k,j]]+=1
 for (i,k,w),c in acc.items():adj[i].append((k,w,c))
 return adj,convert,len(pla),len(extra)
def moment_poly(L,M,cyl,K):
 adj,convert,Np,Nb=build(L,M,cyl);n=len(adj);mom=[Counter({0:n})]+[Counter()for i in range(K)]
 for rt in range(n):
  dist={rt:0};fr=[rt]
  for d in range(1,K+1):
   fx=[]
   for a in fr:
    for b,w,c in adj[a]:
     if b not in dist:dist[b]=d;fx.append(b)
   fr=fx
  dp={rt:{0:1}}
  for t in range(1,K+1):
   nxt={}
   for a,D in dp.items():
    for b,w,c in adj[a]:
     if dist[b]>K-t:continue
     to=nxt.setdefault(b,{})
     for f,v in D.items():
      g=f^w;to[g]=to.get(g,0)+c*v
   dp=nxt
   for f,v in dp.get(rt,{}).items():mom[t][convert(f)]+=v
 return mom,Np,Nb
def test(L,M,cyl,k):
 nodes=gauss_nodes(k);p=hermite(nodes);mom,Np,Nb=moment_poly(L,M,cyl,2*k-1)
 poly=defaultdict(F)
 for m,c in zip(mom,p):
  for a,v in m.items():poly[a]+=c*v
 plus=sum(poly.values())
 # For each positive singleton, penalty; negative monomials allocated conservatively to each flipped bit.
 delta=[2*poly.get(1<<i,F(0))for i in range(Nb)]
 for a,c in poly.items():
  if a and a.bit_count()>1 and c<0:
   for i in range(Nb):
    if a>>i&1:delta[i]+=2*c
 # Any d_i<0 costs additive allowance. If winding coefficient arbitrary, separate.
 weak=plus-sum(min(F(0),x)for x in delta)
 print(L,M,cyl,k,"nodes",[float(x)for x in nodes],"poly terms",len(poly),"trace allplus",float(plus),"universal",float(weak),"delta min/max",[float(min(delta[:Np])),float(max(delta[:Np]))],"neg",sum(x<0 for x in delta[:Np]),"winding",float(delta[-1])if cyl else None,flush=True)
 return poly,delta,plus,weak

from scipy.optimize import minimize
def optimize(L,M,cyl,k,trial):
 mom,Np,Nb=moment_poly(L,M,cyl,2*k-1)
 masks=sorted(set(a for m in mom for a in m));A=np.array([[m.get(a,0)for m in mom]for a in masks],float)
 Msplit=np.zeros((Nb,len(masks)),float)
 for j,a in enumerate(masks):
  if a.bit_count()==1:Msplit[a.bit_length()-1,j]=2
 # absolute reserve only negative multi-body terms
 Mmult=np.array([[2 if a.bit_count()>1 and a>>i&1 else 0 for a in masks]for i in range(Nb)],float)
 def params(z):
  # arbitrary sorted positive nodes; optimization unconstrained via accepting range.
  if min(z)<=.05 or max(z)>=3.1 or min(np.diff(z))<.05:return None
  a=[];b=[]
  for s in z:
   x=s*s;a.append([x**j for j in range(2*k)]);b.append(s)
   a.append([0]+[j*x**(j-1)for j in range(1,2*k)]);b.append(1/(2*s))
  p=np.linalg.solve(np.asarray(a),b);c=A@p;delta=Msplit@c+Mmult@np.minimum(c,0)
  C=sum(c);w=min(delta[-1],0)if cyl else 0
  dp=np.sort(delta[:Np]);prefix=np.cumsum(dp)
  # bound for at least K defects using min subsequent prefix
  prefix=np.minimum.accumulate(prefix[::-1])[::-1]
  return C-w, dp, prefix
 def exact(z):
  nodes=[F(round(10000*x),10000)for x in z];p=hermite(nodes);poly=defaultdict(F)
  for a,c in zip(mom,p):
   for m,v in a.items():poly[m]+=c*v
  plus=sum(poly.values());delta=[2*poly.get(1<<i,F(0))for i in range(Nb)]
  for a,c in poly.items():
   if a.bit_count()>1 and c<0:
    for i in range(Nb):
     if a>>i&1:delta[i]+=2*c
  C=plus-(min(F(0),delta[-1])if cyl else 0)
  dp=sorted(delta[:Np]);pre=[F(0)]
  for d in dp:pre.append(pre[-1]+d)
  cap=max(i for i in range(Np+1)if C-pre[i]>=trial)
  return nodes, C-min(pre),C,cap,delta
 start=np.array([float(x)for x in gauss_nodes(k)])
 baseline=exact(start);best=baseline
 # Target class-exclusion objective: minimize bound on trace over ≥K vortices.
 for target in range(max(1,baseline[3]-12),baseline[3]+1,3):
  def cost(z):
   q=params(z)
   if q is None:return 1e8
   C,dp,pre=q
   return C-pre[target-1]
  r=minimize(cost,start,method='Nelder-Mead',options={'maxiter':250,'xatol':1e-5,'fatol':1e-6})
  try:e=exact(r.x)
  except (ZeroDivisionError,StopIteration,ValueError):continue
  if e[3]<best[3] or (e[3]==best[3] and e[1]<best[1]):best=e
 print("optimization",L,M,cyl,k,"base cap",baseline[3],"base lower",float(-baseline[1]),"best nodes",[str(x)for x in best[0]],"best cap",best[3],"best raw lower",float(-best[1]),"delta range",float(min(best[4])),float(max(best[4])),"Np",Np,flush=True)
for L,M,c,trial in [(7,7,False,F('71.94840252')),(11,11,False,F('182.23409808')),(6,6,True,F('54.46984748'))]:
 for k in (4,5):optimize(L,M,c,k,trial)
