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
def dual_lower(B):
 # exact bigint dual from rounded SVD factors, wide for all dimensions
 W,s,V=np.linalg.svd(B.astype(float),full_matrices=False)
 Q=1<<38
 U=np.rint(W*Q).astype(object);V=np.rint(V*Q).astype(object)
 U=np.vectorize(int,otypes=[object])(U);V=np.vectorize(int,otypes=[object])(V)
 a,b=B.shape;n=min(a,b)
 GU=U.T@U-Q**2*np.eye(n,dtype=object);GV=V@V.T-Q**2*np.eye(n,dtype=object)
 du=max(sum(abs(int(x))for x in row)for row in GU);dv=max(sum(abs(int(x))for x in row)for row in GV)
 return F(sum(int(x)for x in (B*(U@V)).ravel()),Q**2+du+dv)

def trial_bound(L,M,cyl):
 X=list(product(range(L),range(M)));idx={x:i for i,x in enumerate(X)}
 B=np.zeros((len(X),len(X)),dtype=np.int64)
 for i,(x,y)in enumerate(X):
  for dx,dy in ((0,0),(-1,0),(0,-1)):
   a,b=x+dx,y+dy
   if cyl:b%=M
   if(a,b)in idx:B[i,idx[a,b]]=1
 assert np.count_nonzero(B)<3*len(X) # dangling gauge modes can meet physical parity
 return dual_lower(B)
def exact_case(L,M,cyl,k,nodes,trial):
 assert len(nodes)==k and all(x>0 for x in nodes)and len(set(nodes))==k
 p=hermite(nodes);assert len(p)==2*k
 for s in nodes:
  x=s*s
  assert sum(c*x**j for j,c in enumerate(p))==s
  assert sum(j*c*x**(j-1)for j,c in enumerate(p)if j)==1/(2*s)
 mom,Np,Nb=moment_poly(L,M,cyl,2*k-1)
 assert all(sum(c for c in m.values())>=0 for m in mom)
 # Exact polynomial on gauge/flux signs. Each monomial coefficient is exact integer moment count times exact rational p_j.
 poly=defaultdict(F)
 for m,c in zip(mom,p):
  for a,v in m.items():poly[a]+=c*v
 plus=sum(poly.values());delta=[2*poly.get(1<<i,F(0))for i in range(Nb)]
 for a,c in poly.items():
  if a.bit_count()>1 and c<0:
   for i in range(Nb):
    if a>>i&1:delta[i]+=2*c
 dp=sorted(delta[:Np]);pre=[F(0)]
 for d in dp:pre.append(pre[-1]+d)
 C=plus-(min(F(0),delta[-1])if cyl else 0)
 universal=C-min(pre)
 feasible=[i for i in range(Np+1)if C-pre[i]>=trial]
 assert feasible
 cap=max(feasible)
 gap=min(trial-C+pre[i]for i in range(cap+1,Np+1))if cap<Np else F(0)
 # independent allplus direct matrix moments: compare trace p with exact integer matrix power.
 X=list(product(range(L),range(M)));idx={x:i for i,x in enumerate(X)};B=np.zeros((len(X),len(X)),dtype=object)
 for i,(x,y)in enumerate(X):
  for dx,dy in ((0,0),(-1,0),(0,-1)):
   a,b=x+dx,y+dy
   if cyl:b%=M
   if(a,b)in idx:B[i,idx[a,b]]=1
 A=B@B.T;P=np.eye(len(X),dtype=object)
 for j,m in enumerate(mom):
  assert sum(m.values())==int(np.trace(P));P=P@A
 print("case",L,M,cyl,k,[str(x)for x in nodes],"moment terms",len(poly),"raw lower",float(-universal),"trial upper",float(-trial),"cap",cap,"of",Np,"strict gap excluded",float(gap),flush=True)
 return dict(nodes=[str(x)for x in nodes],degree=2*k-1,lower=str(-universal),physical_trial_upper=str(-trial),cap=cap,plaquettes=Np,excluded_gap=str(gap),moment_counts=[len(m)for m in mom],coefficient_count=len(poly),delta_min=str(min(delta[:Np])),delta_max=str(max(delta[:Np])))
# Fixed numerical proposal nodes, not proof inputs except rational values in Hermite identity.
cases=[
 (7,7,False,[(4,['1257/2000','1919/1250','4659/2000','1393/500']),(5,['6507/10000','13044/10000','20294/10000','25892/10000','29204/10000'])]),
 (11,11,False,[(4,['6711/10000','1969/1250','4671/2000','5603/2000']),(5,['6507/10000','13044/10000','20294/10000','25892/10000','29204/10000'])]),
 (6,6,True,[(4,['57/80','1579/1000','1483/625','7101/2500'])])]
import json
out=[]
for L,M,cyl,ps in cases:
 trial=trial_bound(L,M,cyl)
 rows=[exact_case(L,M,cyl,k,[F(x)for x in nodes],trial)for k,nodes in ps]
 best=max(F(r['lower'])for r in rows);cap=min(r['cap']for r in rows)
 out.append(dict(L=L,M=M,cylinder=cyl,raw_lower=str(best),raw_upper=str(-trial),vortex_count_max=cap,plaquettes=rows[0]['plaquettes'],proofs=rows))
print("FINAL_JSON",json.dumps(out,separators=(',',':')))
