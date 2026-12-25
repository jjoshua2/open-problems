# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter,defaultdict
from fractions import Fraction as F
from math import isqrt
import sympy as sp
from math import comb
def opengeom(L,M,cyl):
 cells=list(product(range(L),range(M)));N=len(cells);idx={p:i for i,p in enumerate(cells)}
 def key(x,y):return (x,y%M) if cyl else (x,y)
 E=[]
 for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0))):
  for x,y in reversed(cells):
   z=key(x-dx,y-dy)
   if z in idx:E.append((idx[x,y],idx[z],c))
 assert len({(a,b)for a,b,c in E})==len(E)
 adj=[[]for _ in range(2*N)]
 for i,(a,b,c)in enumerate(E):adj[a].append((N+b,i));adj[N+b].append((a,i))
 seen={0};q=deque([0]);tree=set()
 while q:
  i=q.popleft()
  for j,k in adj[i]:
   if j not in seen:seen.add(j);q.append(j);tree.add(k)
 assert len(seen)==2*N and len(tree)==2*N-1
 ch=[i for i in range(len(E))if i not in tree];pos={k:i for i,k in enumerate(ch)}
 ei={(a,b):j for j,(a,b,c)in enumerate(E)};faces=[]
 for x,y in cells:
  AA=[key(x,y),key(x-1,y+1),key(x,y+1)]
  BB=[key(x-1,y),key(x-1,y+1),key(x,y)]
  if not all(z in idx for z in AA+BB):continue
  A=[idx[z]for z in AA];B=[idx[z]for z in BB]
  edges=[ei[A[i],B[i]]for i in range(3)]+[ei[A[(i+1)%3],B[i]]for i in range(3)]
  assert len(set(edges))==6
  faces.append(edges)
 fp=[sum(1<<pos[j]for j in face if j in pos)for face in faces]
 piv={}
 for x in fp:
  while x:
   k=x.bit_length()-1
   if k in piv:x^=piv[k]
   else:piv[k]=x;break
 assert len(piv)==len(faces) and len(ch)==len(faces)+int(cyl)
 assert 3*2*N-2*len(E)>0 and (3*2*N-2*len(E))%2==0
 return N,E,ch,faces,fp,adj
# Independent meet-in-the-middle exact moments in physical flux coordinates.
from math import comb
def coords(L,M,cyl):
 N,E,ch,faces,fp,adj=opengeom(L,M,cyl);pos={i:k for k,i in enumerate(ch)}
 # Exact author winding coordinate: first independent chord basis bit after physical faces.
 if cyl:
  ae=sorted(range(len(E)),key=lambda i:(E[i][0],(E[i][2]+1)%3))
  pa=list(range(2*N));at=[];ac=[]
  def root(i):
   while pa[i]!=i:i=pa[i]
   return i
  for j in ae:
   a,b,c=E[j];x,y=root(a),root(N+b)
   if x!=y:pa[x]=y;at.append(j)
   else:ac.append(j)
  apos={j:i for i,j in enumerate(ac)}
  ap=[sum(1<<apos[j]for j in f if j in apos)for f in faces]
  basis={}
  def add(x):
   while x:
    k=x.bit_length()-1
    if k in basis:x^=basis[k]
    else:basis[k]=x;return True
   return False
  for x in ap:assert add(x)
  j=next(j for j in range(len(ac))if add(1<<j))
  chord=ac[j];a,b,c=E[chord];dest=N+b
  T=[[]for _ in range(2*N)]
  for h in at:
   x,y,c=E[h];T[x].append((N+y,h));T[N+y].append((x,h))
  seen={a:[]};q=deque([a])
  while dest not in seen:
   v=q.popleft()
   for u,h in T[v]:
    if u not in seen:seen[u]=seen[v]+[h];q.append(u)
  cycle=seen[dest]+[chord]
  fp.append(sum(1<<pos[i]for i in cycle if i in pos))
 # GF2 elimination convert independent chord bits to physical face bits and author extra winding.
 basis={}
 for j,x in enumerate(fp):
  z=1<<j
  while x:
   k=x.bit_length()-1
   if k in basis:x^=basis[k][0];z^=basis[k][1]
   else:basis[k]=(x,z);break
  assert x
 assert len(basis)==len(ch)
 def convert(x):
  z=0
  while x:
   k=x.bit_length()-1;x^=basis[k][0];z^=basis[k][1]
  return z
 ew={i:convert(1<<pos[i])if i in pos else 0 for i in range(len(E))}
 byB=defaultdict(list)
 for i,(a,b,c)in enumerate(E):byB[b].append((a,ew[i]))
 M=[defaultdict(int)for _ in range(N)]
 for z in byB.values():
  for(a,x)in z:
   for(b,y)in z:M[a][b,x^y]+=1
 return N,E,M,len(faces),len(ch)
def moments(L,M,cyl,K):
 N,E,adj,nf,nc=coords(L,M,cyl);mom=[Counter()for _ in range(K+1)]
 # Tr M^k=Σ_{i,j} (M^floor(k/2))_ij (M^ceil(k/2))_ji.
 # M symmetric even as Walsh polynomial. Build paths only half length.
 for root in range(N):
  layer=[{root:{0:1}}]
  for t in range(1,(K+1)//2+1):
   z={}
   for a,m in layer[-1].items():
    for (b,f),v in adj[a].items():
     q=z.setdefault(b,defaultdict(int))
     for g,c in m.items():q[f^g]+=c*v
   layer.append(z)
  for k in range(K+1):
   a,b=layer[k//2],layer[(k+1)//2]
   for j,x in a.items():
    if j not in b:continue
    for f,v in x.items():
     for h,c in b[j].items():mom[k][f^h]+=v*c
 # Literal allplus moment check with independent direct matrix.
 B=np.zeros((N,N),dtype=object)
 for a,b,c in E:B[a,b]=1
 X=B@B.T;Y=np.eye(N,dtype=object)
 for m in mom:assert sum(m.values())==int(np.trace(Y));Y=Y@X
 return N,mom,nf,nc,B

import numpy as np
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
from math import sqrt,isqrt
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
from decimal import Decimal as Dec,Context,ROUND_FLOOR,ROUND_CEILING,InvalidOperation,DivisionByZero,Overflow,Underflow,Subnormal
from functools import lru_cache
import json
Clo=Context(prec=45,rounding=ROUND_FLOOR,Emin=-999999,Emax=999999)
Chi=Context(prec=45,rounding=ROUND_CEILING,Emin=-999999,Emax=999999)
for C in (Clo,Chi):
 for t in (InvalidOperation,DivisionByZero,Overflow,Underflow,Subnormal):C.traps[t]=True
Z=Dec(0);O=Dec(1)
def dyad(x,C):
 x=F(x);return C.divide(Dec(x.numerator),Dec(x.denominator))
def add(x,y):return Clo.add(x[0],y[0]),Chi.add(x[1],y[1])
def mul(x,y):
 assert x[0]>=0 and y[0]>=0
 return Clo.multiply(x[0],y[0]),Chi.multiply(x[1],y[1])
@lru_cache(maxsize=None)
def expi(x):
 # exact rational scaling and positive Taylor, no Decimal elementary transcendental.
 x=F(x);neg=x<0;x=abs(x);r=0
 while x>F(1,8):x/=2;r+=1
 ylo=dyad(x,Clo);yhi=dyad(x,Chi)
 def series(y,C,upper):
  a=s=O
  for k in range(1,33):
   a=C.divide(C.multiply(a,y),Dec(k));s=C.add(s,a)
  if upper:s=C.add(s,C.multiply(Dec(2),C.divide(C.multiply(a,y),Dec(33))))
  for _ in range(r):s=C.multiply(s,s)
  return s
 a,b=series(ylo,Clo,False),series(yhi,Chi,True)
 return (Clo.divide(O,b),Chi.divide(O,a))if neg else(a,b)
def ln_small(x):
 # exact x in [1,2], z∈[0,1/3], ln=2*atanh z. Tail < 2 * first missing term; use 3×last/next on upper.
 assert F(1)<=x<=F(2);z=(x-1)/(x+1)
 def series(C,up):
  y=dyad(z,C);w=C.multiply(y,y);a=y;s=Z
  for m in range(80):
   s=C.add(s,C.divide(a,Dec(2*m+1)));a=C.multiply(a,w)
  if up:s=C.add(s,C.multiply(Dec(2),C.divide(a,Dec(161))))
  return C.multiply(Dec(2),s)
 return series(Clo,False),series(Chi,True)
L2=ln_small(F(2))
def lni(x):
 x=F(x);assert x>0;k=0
 while x>=2:x/=2;k+=1
 while x<1:x*=2;k-=1
 a,b=ln_small(x)
 if k>=0:return Clo.add(a,Clo.multiply(Dec(k),L2[0])),Chi.add(b,Chi.multiply(Dec(k),L2[1]))
 return Clo.add(a,Clo.multiply(Dec(k),L2[1])),Chi.add(b,Chi.multiply(Dec(k),L2[0]))

def high_precision(B):
 Q=1<<38; a,b=B.shape;n=min(a,b)
 u,s,v=np.linalg.svd(B.astype(float),full_matrices=False)
 def convert(A):return np.vectorize(int,otypes=[object])(np.rint(A*Q).astype(object))
 U=convert(u);S=convert(s);V=convert(v);assert all(x>=0 for x in S)
 R=B.astype(object)*Q**3-(U*S[None,:])@V
 rup=(np.abs(R)+Q**2-1)//Q**2
 def cs(x):j=isqrt(int(x));return j+(j*j<int(x))
 rho=cs(n*sum(int(x)**2 for x in rup.ravel()))
 un=[cs(sum(int(x)**2 for x in U[:,j]))for j in range(n)]
 vn=[cs(sum(int(x)**2 for x in V[j,:]))for j in range(n)]
 trhi=F(sum(int(s)*a*b for s,a,b in zip(S,un,vn)),Q**3)+F(rho,Q)
 Gu=U.T@U-Q**2*np.eye(n,dtype=object);Gv=V@V.T-Q**2*np.eye(n,dtype=object)
 du=max(sum(abs(int(x))for x in row)for row in Gu);dv=max(sum(abs(int(x))for x in row)for row in Gv)
 assert du+dv<Q**2
 dual=sum(int(x)for x in (B*(U@V)).ravel())
 trlo=F(dual,Q**2+du+dv)
 sml=max(F(0),F(int(S[-1]),Q)*(1-F(du+dv,Q**2))-F(rho,Q))
 smu=F(int(S[-1]),Q)*(1+F(du+dv,Q**2))+F(rho,Q)
 return trlo,trhi,sml,smu

def phival(s,beta):
 # φ(s²)=βs+ln(1+exp(-2βs)), derivative φ'(s²)=β/(2s) (1-w)/(1+w).
 w=expi(-2*beta*s)
 f=(dyad(beta*s+F(lni(Clo.add(O,w[0]))[0]),Clo),dyad(beta*s+F(lni(Chi.add(O,w[1]))[1]),Chi))
 if s==0:return tuple(map(F,f)),None
 # decreasing in w, exact Fraction endpoints
 a,b=map(F,w);dlo=beta/(2*s)*(1-b)/(1+b);dhi=beta/(2*s)*(1-a)/(1+a)
 assert dlo<=dhi and F(f[0])<=F(f[1])
 return tuple(map(F,f)),(dlo,dhi)
def coeffs(nodes,beta,lower):
 k=len(nodes);n=2*k+int(lower);A=[];vals=[]
 if lower:
  A.append([F(1)]+[F(0)]*(n-1));vals.append(tuple(map(F,L2)))
 for s in nodes:
  x=s*s;v,der=phival(s,beta)
  A.append([x**j for j in range(n)]);vals.append(v)
  A.append([F(0)]+[j*x**(j-1)for j in range(1,n)]);vals.append(der)
 # exact inverse
 A=[row+[F(i==j)for j in range(n)]for i,row in enumerate(A)]
 for j in range(n):
  i=next(i for i in range(j,n)if A[i][j]);A[i],A[j]=A[j],A[i];q=A[j][j];A[j]=[x/q for x in A[j]]
  for i in range(n):
   if i!=j:
    q=A[i][j]
    if q:A[i]=[x-q*y for x,y in zip(A[i],A[j])]
 assert all(A[i][:n]==[F(i==j)for j in range(n)]for i in range(n))
 p=[]
 for j in range(n):
  lo=sum(q*(vals[i][0]if q>=0 else vals[i][1])for i,q in enumerate(A[j][n:]))
  hi=sum(q*(vals[i][1]if q>=0 else vals[i][0])for i,q in enumerate(A[j][n:]))
  assert lo<=hi
  # rational outward coefficient rounding; x^j≥0.
  Q=10**30;u=lo*Q if lower else hi*Q
  p.append(F(u.numerator//u.denominator if lower else -((-u.numerator)//u.denominator),Q))
 return p
def envelope(mom,Nb,p,lower):
 poly=defaultdict(F)
 for a,c in zip(mom,p):
  for m,v in a.items():poly[m]+=c*v
 C=sum(poly.values());delta=[2*poly.get(1<<i,F(0))for i in range(Nb)]
 for a,c in poly.items():
  if a.bit_count()>1 and ((c>0)if lower else(c<0)):
   for i in range(Nb):
    if a>>i&1:delta[i]+=2*c
 return C,delta
def partition(C,delta,Np,lower):
 # fixed lower or upper for each gauge weight exp(C-Σδ z)
 ctx=Clo if lower else Chi;j=0 if lower else 1
 arr=[O]
 for d in delta[:Np]:
  w=expi(-d)[j];out=[Z]*(len(arr)+1)
  for k,z in enumerate(arr):
   out[k]=ctx.add(out[k],z);out[k+1]=ctx.add(out[k+1],ctx.multiply(z,w))
  arr=out
 scale=expi(C)[j]
 if len(delta)>Np:scale=ctx.multiply(scale,ctx.add(O,expi(-delta[-1])[j]))
 return [ctx.multiply(scale,z)for z in arr]
def Ztrial(B,beta):
 # exact high precision singular proposal and nuclear perturbation error bound; returns rigorous log Z_matter lower
 Q=1<<38;n=B.shape[0];u,s,v=np.linalg.svd(B.astype(float),full_matrices=False)
 cv=lambda A:np.vectorize(int,otypes=[object])(np.rint(A*Q).astype(object))
 U,S,V=cv(u),cv(s),cv(v);assert all(x>=0 for x in S)
 R=B.astype(object)*Q**3-(U*S[None,:])@V;rr=(np.abs(R)+Q**2-1)//Q**2
 def cs(x):j=isqrt(int(x));return j+(j*j<int(x))
 rho=F(cs(n*sum(int(x)**2 for x in rr.ravel())),Q)
 Gu=U.T@U-Q**2*np.eye(n,dtype=object);Gv=V@V.T-Q**2*np.eye(n,dtype=object)
 du=F(max(sum(abs(int(x))for x in row)for row in Gu),Q**2);dv=F(max(sum(abs(int(x))for x in row)for row in Gv),Q**2);assert du+dv<1
 eps=rho+(du+dv+du*dv)*F(sum(S),Q)
 # d/ds φ(s²)=βtanh(βs) bounded by β.
 return sum(phival(F(int(s),Q),beta)[0][0]for s in S)-beta*eps
def getB(L,M,cyl):
 X=list(product(range(L),range(M)));ix={x:i for i,x in enumerate(X)};B=np.zeros((len(X),len(X)),dtype=np.int64)
 for i,(x,y)in enumerate(X):
  for dx,dy in ((0,0),(-1,0),(0,-1)):
   a,b=x+dx,y+dy
   if cyl:b%=M
   if(a,b)in ix:B[i,ix[a,b]]=1
 return B
def sumi(A,ctx):return __import__('functools').reduce(ctx.add,A,Z)
def prob(A,B):
 # A and B positive lower/upper mass intervals
 return Clo.divide(A[0],Chi.add(A[0],B[1])),Chi.divide(A[1],Clo.add(A[1],B[0]))
def estimate(mom,Np,Nb,B,beta,nodes,k):
 pU=coeffs(nodes,beta,False);pL=coeffs(nodes,beta,True)
 CU,dU=envelope(mom,Nb,pU,False);CL,dL=envelope(mom,Nb,pL,True)
 U=partition(CU,dU,Np,False);A=partition(CL,dL,Np,True)
 assert all(a<=u for a,u in zip(A,U))
 # known W-free physical candidate gives additional mass lower at m=0; not add to existing (overlap).
 trial=Ztrial(B,beta);A[0]=max(A[0],expi(trial)[0]);assert A[0]<=U[0]
 Tlo=sumi(A,Clo);Thi=sumi(U,Chi)
 lower_mean=Clo.divide(sumi([Clo.multiply(Dec(j),x)for j,x in enumerate(A)],Clo),Chi.multiply(Dec(Np),Thi))
 upper_mean=Chi.divide(sumi([Chi.multiply(Dec(j),x)for j,x in enumerate(U)],Chi),Clo.multiply(Dec(Np),Tlo))
 # use both vortex and no-vortex complementary mean, clip to [0,1]
 noLo=Clo.divide(sumi([Clo.multiply(Dec(Np-j),x)for j,x in enumerate(A)],Clo),Chi.multiply(Dec(Np),Thi))
 noHi=Chi.divide(sumi([Chi.multiply(Dec(Np-j),x)for j,x in enumerate(U)],Chi),Clo.multiply(Dec(Np),Tlo))
 mean=(max(Z,lower_mean,Clo.subtract(O,noHi)),min(O,upper_mean,Chi.subtract(O,noLo)))
 # guaranteed tail P(m>=k); bound quantile at 95% and lower quantile >95%.
 tails=[]
 for j in range(1,Np+1):
  tails.append(prob((sumi(A[j:],Clo),sumi(U[j:],Chi)),(sumi(A[:j],Clo),sumi(U[:j],Chi))))
 cap=next((j for j,q in enumerate(tails)if q[1]<=Dec('.05')),Np)
 floor=max([j+1 for j,q in enumerate(tails)if q[0]>=Dec('.95')],default=0)
 N=2*B.shape[0];E=int(np.count_nonzero(B));d=(3*N-2*E)//2;assert d>0 and 2*d==3*N-2*E and d-1+B.shape[0]+Nb==N
 llo=lni(Tlo)[0];lhi=lni(Thi)[1]
 loglo=Clo.add(llo,Clo.multiply(Dec(d-1),L2[0]));loghi=Chi.add(lhi,Chi.multiply(Dec(d-1),L2[1]))
 # raw free energy -log Z/beta
 Fr=(dyad(-F(loghi)/beta,Clo),dyad(-F(loglo)/beta,Chi))
 return dict(mean=mean,confidence_vortex_count_min=floor,confidence_vortex_count_max=cap,rawF=Fr,any=tails[0],tails=tails,logZ=(loglo,loghi),deltaU=(float(min(dU)),float(max(dU))),deltaL=(float(min(dL)),float(max(dL))))
def poly_coeff(mom,p):
 C=defaultdict(F)
 for a,c in zip(mom,p):
  for m,v in a.items():C[m]+=c*v
 return C
def conditional_probs(U,L,Np):
 diff={m:U.get(m,F(0))-L.get(m,F(0))for m in set(U)|set(L)}
 Dmax=diff.get(0,F(0))+sum(abs(v)for m,v in diff.items()if m);assert Dmax>=0
 other=[F(0)]*Np
 for m,c in U.items():
  if m.bit_count()>1:
   mask=m & ((1<<Np)-1)
   while mask:
    t=mask&-mask;other[t.bit_length()-1]+=2*abs(c);mask^=t
 out=[]
 for i in range(Np):
  central=-2*U.get(1<<i,F(0));lo=central-other[i]-Dmax;hi=central+other[i]+Dmax
  a=expi(lo)[0];b=expi(hi)[1]
  out.append((Clo.divide(a,Chi.add(O,a)),Chi.divide(b,Clo.add(O,b))))
 return out
def bernoulli(ps,C,lower):
 arr=[O]
 for p in ps:
  # p is exact decimal; complement otherwise rounding direction.
  cp=C.subtract(O,p)
  z=[Z]*(len(arr)+1)
  for i,a in enumerate(arr):
   z[i]=C.add(z[i],C.multiply(a,cp));z[i+1]=C.add(z[i+1],C.multiply(a,p))
  arr=z
 return arr
def radau_nodes(k):
 steps=[(0,0,3),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1),(1,-1,1),(-1,1,1)]
 d={(0,0):1};m=[1]
 for t in range(1,2*k+2):
  nxt=defaultdict(int)
  for (x,y),v in d.items():
   for dx,dy,c in steps:nxt[x+dx,y+dy]+=c*v
  d=nxt;m.append(d[0,0])
 H=np.array([[m[i+j+1]for j in range(k)]for i in range(k)],float);rhs=-np.array([m[k+i+1]for i in range(k)],float)
 c=np.linalg.solve(H,rhs);roots=sorted(np.roots(list(reversed(list(c)+[1]))))
 return [F(round(10000*sqrt(x)),10000)for x in roots]
# Fixed rational nodes from bounded Gaussian / Radau and prior physical count optimizer.
GU={4:list(map(F,['7751/10000','15747/10000','4763/2000','14393/5000'])),5:list(map(F,['6507/10000','3261/2500','10147/5000','6473/2500','7301/2500']))}
RL={4:list(map(F,['1287/1250','18253/10000','24977/10000','29021/10000'])),5:list(map(F,['2267/2500','15461/10000','10891/5000','6637/2500','29333/10000']))}
OPT={(7,7,False):list(map(F,['1257/2000','1919/1250','4659/2000','1393/500'])),(11,11,False):list(map(F,['6711/10000','1969/1250','4671/2000','5603/2000'])),(6,6,True):list(map(F,['57/80','1579/1000','1483/625','7101/2500']))}
def combine(x,y):
 r=(max(x[0],y[0]),min(x[1],y[1]));assert r[0]<=r[1];return r
def certify_thermal(mom,Np,Nb,B,beta,nodeU,nodeL,trial,conditional):
 pU=coeffs(nodeU,beta,False);pL=coeffs(nodeL,beta,True)
 CU,dU=envelope(mom,Nb,pU,False);CL,dL=envelope(mom,Nb,pL,True)
 U=partition(CU,dU,Np,False);A=partition(CL,dL,Np,True)
 assert all(a<=u for a,u in zip(A,U))
 A[0]=max(A[0],expi(trial)[0]);assert A[0]<=U[0]
 Tlo=sumi(A,Clo);Thi=sumi(U,Chi)
 tails=[]
 for j in range(1,Np+1):
  tails.append(prob((sumi(A[j:],Clo),sumi(U[j:],Chi)),(sumi(A[:j],Clo),sumi(U[:j],Chi))))
 # direct mean and tail integration, combine.
 mlo=Clo.divide(sumi([Clo.multiply(Dec(j),x)for j,x in enumerate(A)],Clo),Chi.multiply(Dec(Np),Thi))
 mhi=Chi.divide(sumi([Chi.multiply(Dec(j),x)for j,x in enumerate(U)],Chi),Clo.multiply(Dec(Np),Tlo))
 mean=(max(Z,mlo),min(O,mhi))
 if conditional:
  P=conditional_probs(poly_coeff(mom,pU),poly_coeff(mom,pL),Np)
  # Marginal and tail via exact stochastic product domination.
  a=bernoulli([x[0]for x in P],Clo,True);b=bernoulli([x[1]for x in P],Chi,False)
  for j in range(1,Np+1):
   q=(max(Z,sumi(a[j:],Clo)),min(O,sumi(b[j:],Chi)))
   tails[j-1]=combine(tails[j-1],q)
  mean=combine(mean,(Clo.divide(sumi([x[0]for x in P],Clo),Dec(Np)),Chi.divide(sumi([x[1]for x in P],Chi),Dec(Np))))
 mean=combine(mean,(Clo.divide(sumi([x[0]for x in tails],Clo),Dec(Np)),Chi.divide(sumi([x[1]for x in tails],Chi),Dec(Np))))
 N=2*B.shape[0];E=int(np.count_nonzero(B));d=(3*N-2*E)//2;assert d>0 and 2*d==3*N-2*E and d-1+B.shape[0]+Nb==N
 loglo=Clo.add(lni(Tlo)[0],Clo.multiply(Dec(d-1),L2[0]));loghi=Chi.add(lni(Thi)[1],Chi.multiply(Dec(d-1),L2[1]))
 Fr=(dyad(-F(loghi)/beta,Clo),dyad(-F(loglo)/beta,Chi))
 return dict(mean=mean,tails=tails,rawF=Fr,du_min=str(min(dU[:Np])),du_max=str(max(dU[:Np])),dl_min=str(min(dL[:Np])),dl_max=str(max(dL[:Np])))
def run(L,M,cyl):
 B=getB(L,M,cyl);mom,Np,Nb=moment_poly(L,M,cyl,10)
 # independent direct exact all-plus traces, all moment orders.
 A=B.astype(object)@B.astype(object).T;P=np.eye(B.shape[0],dtype=object)
 for j,m in enumerate(mom):assert sum(m.values())==int(np.trace(P));P=P@A
 out=[]
 for T in map(F,('0.001','0.002','0.005','0.01','0.02','0.05','0.1','0.2','0.5','1')):
  beta=1/(4*T);trial=Ztrial(B,beta)
  choices=[(GU[4],RL[4]),(OPT[L,M,cyl],RL[4])]if T<=F(1,20)else[(GU[4],RL[4]),(GU[5],RL[5])]
  results=[certify_thermal(mom,Np,Nb,B,beta,u,l,trial,T>=F(1,10))for u,l in choices]
  r=results[0]
  for s in results[1:]:
   r={**r,'mean':combine(r['mean'],s['mean']),'tails':[combine(a,b)for a,b in zip(r['tails'],s['tails'])],'rawF':combine(r['rawF'],s['rawF'])}
  # two one-sided 97.5% guarantees imply joint at least95%; explicit 95% one-sided cap too.
  tails=r['tails']
  qlo=max([j+1 for j,q in enumerate(tails)if q[0]>=Dec('.975')],default=0)
  qhi=next((j for j,q in enumerate(tails)if q[1]<=Dec('.025')),Np)
  cap95=next((j for j,q in enumerate(tails)if q[1]<=Dec('.05')),Np)
  assert qlo<=qhi
  out.append(dict(T_spin=str(T),mean_flux_fraction=list(map(str,r['mean'])),raw_F=list(map(str,r['rawF'])),P_any=list(map(str,tails[0])),joint95_count_interval=[qlo,qhi],one_sided95_count_cap=cap95,tail_P_count_ge=[list(map(str,q))for q in tails],nodes=[dict(upper=list(map(str,u)),lower=list(map(str,l)))for u,l in choices]))
  print("FINAL",L,M,cyl,T,"mean",tuple(map(float,r['mean'])),"joint95",[qlo,qhi],"one-sided95 cap",cap95,"rawF",tuple(map(float,r['rawF'])),"any",tuple(map(float,tails[0])),flush=True)
 return dict(L=L,M=M,cyl=cyl,N=2*B.shape[0],plaquettes=Np,rows=out)
import json


# Reconstruct every moment independently via BFS tree/half-path convolution above.
def moment_poly(L,M,cyl,K):
 n,m,nf,nc,B=moments(L,M,cyl,K);return m,nf,nc
from decimal import ROUND_HALF_EVEN
Cnear=Context(prec=60,rounding=ROUND_HALF_EVEN);CL60=Context(prec=60,rounding=ROUND_FLOOR);CH60=Context(prec=60,rounding=ROUND_CEILING)
@lru_cache(None)
def expi(x):
 x=F(x);return Cnear.next_minus(Cnear.exp(dyad(x,CL60))),Cnear.next_plus(Cnear.exp(dyad(x,CH60)))
def lni(x):
 x=F(x);a=dyad(x,CL60);b=dyad(x,CH60)
 return (Dec(0) if a==1 else Cnear.next_minus(Cnear.ln(a))), (Dec(0) if b==1 else Cnear.next_plus(Cnear.ln(b)))
L2=lni(F(2))
# Independent Hermite cardinal polynomial upper and node-zero correction lower.
def p_add(a,b):
 return [(a[i]if i<len(a)else F(0))+(b[i]if i<len(b)else F(0))for i in range(max(len(a),len(b)))]
def p_mul(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return z
def coeffs(nodes,beta,lower):
 xs=[s*s for s in nodes];basis=[];vals=[]
 pol=[F(1)]
 for x in xs:pol=p_mul(pol,[x*x,-2*x,1])
 for x,s in zip(xs,nodes):
  L=[F(1)]
  for y in xs:
   if y!=x:L=p_mul(L,[-y/(x-y),1/(x-y)])
  d=sum(i*c*x**(i-1)for i,c in enumerate(L)if i)
  LL=p_mul(L,L)
  v=p_mul(LL,[1+2*x*d,-2*d]);z=p_mul(LL,[-x,1])
  basis.extend((v,z));vals.extend(phival(s,beta))
 if lower:
  basis=[p_add(p,p_mul(pol,[-p[0]/pol[0]]))for p in basis]+[[p/pol[0]for p in pol]]
  vals.append(tuple(map(F,L2)))
 # exact cardinal polynomial value and derivative identities, including zero node.
 n=2*len(xs)+int(lower)
 for j,p in enumerate(basis):
  assert len(p)<=n
  for i,x in enumerate(xs):
   assert sum(c*x**k for k,c in enumerate(p))==int(j==2*i)
   assert sum(k*c*x**(k-1)for k,c in enumerate(p)if k)==int(j==2*i+1)
  if lower:assert p[0]==int(j==n-1)
 den=10**31;out=[]
 for k in range(n):
  y=F(0)
  for p,v in zip(basis,vals):
   a=p[k]if k<len(p)else F(0)
   y+=a*v[int((a<0) if lower else (a>=0))]
  y*=den;out.append(F(y.numerator//y.denominator if lower else -(-y.numerator//y.denominator),den))
 return out
# Different dyad Q for trial singular lower; retains exact independent high-precision polar reserve.
def Ztrial(B,beta):
 Q=1<<35;n=B.shape[0];u,s,v=np.linalg.svd(B.astype(float),full_matrices=False)
 cv=lambda A:np.vectorize(int,otypes=[object])(np.rint(A*Q).astype(object))
 U,S,V=cv(u),cv(s),cv(v);assert all(x>=0 for x in S)
 R=B.astype(object)*Q**3-(U*S[None,:])@V
 rr=(np.abs(R)+Q**2-1)//Q**2
 def cs(x):
  j=isqrt(int(x));return j+(j*j<int(x))
 rho=F(cs(n*sum(int(x)**2 for x in rr.ravel())),Q)
 Gu=U.T@U-Q**2*np.eye(n,dtype=object);Gv=V@V.T-Q**2*np.eye(n,dtype=object)
 du=F(max(sum(abs(int(x))for x in r)for r in Gu),Q**2);dv=F(max(sum(abs(int(x))for x in r)for r in Gv),Q**2);assert du+dv<1
 eps=rho+(du+dv+du*dv)*F(sum(S),Q)
 return sum(phival(F(int(s),Q),beta)[0][0]for s in S)-beta*eps

def open_graph(L,M):
 n=L*M;X=list(product(range(L),range(M)));ix={s:i for i,s in enumerate(X)}
 E=[(i,ix[x-dx,y-dy],c)for i,(x,y)in enumerate(X)for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0)))if (x-dx,y-dy)in ix]
 parent=list(range(2*n))
 def root(i):
  while i!=parent[i]:i=parent[i]
  return i
 tree=[];extra=[]
 for i,j,c in E:
  a,b=root(i),root(n+j)
  if a!=b:parent[a]=b;tree.append((i,j,c))
  else:extra.append((i,j,c))
 assert len(tree)==2*n-1 and len(extra)==(L-1)*(M-1)
 M0=np.zeros((n,n),dtype=np.int64)
 for i,j,c in E:M0[i,j]=1
 return M0,extra
D=1<<17
def ceil_sqrt_int(x):
 assert int(x.max(initial=0))<2**62
 y=np.ceil(np.sqrt(x.astype(float))).astype(np.int64)
 while np.any(((y-1)*(y-1)>=x)&(y>0)):y-=((y-1)*(y-1)>=x)&(y>0)
 while np.any(y*y<x):y+=(y*y<x)
 assert np.all(y*y>=x)and np.all((y==0)|((y-1)*(y-1)<x))
 return y
def exact_open_groups(L,M):
 n=L*M;B0,E=open_graph(L,M);X=list(product(range(L),range(M)));ix={x:i for i,x in enumerate(X)}
 pla=[]
 for x,y in X:
  a=[(x,y),(x-1,y+1),(x,y+1)];b=[(x-1,y),(x-1,y+1),(x,y)]
  if all(z in ix for z in a+b):pla.append([(ix[a[t]],ix[b[t]])for t in range(3)]+[(ix[a[(t+1)%3]],ix[b[t]])for t in range(3)])
 assert len(pla)==len(E)==(L-1)*(M-1)
 G={}
 for start in range(0,1<<len(E),128):
  masks=np.arange(start,min(start+128,1<<len(E)),dtype=np.int64)
  B=np.repeat(B0[None,:,:],len(masks),axis=0)
  for k,(i,j,c)in enumerate(E):B[:,i,j]=1-2*((masks>>k)&1)
  U,s,V=np.linalg.svd(B.astype(float));u=np.rint(U*D).astype(np.int64);q=np.maximum(0,np.rint(s*D)).astype(np.int64);v=np.rint(V*D).astype(np.int64)
  assert np.max(np.abs(u))<=D and np.max(np.abs(v))<=D and np.max(q)<=3*D and n*3*D**3+D**3<2**63
  R=B*D**3-(u*q[:,None,:])@v
  r=(np.abs(R)+D**2-1)//D**2
  assert int(r.max())**2*n**3<2**62
  err=ceil_sqrt_int(n*np.sum(r*r,axis=(1,2)))
  du=np.max(np.sum(np.abs(u.transpose(0,2,1)@u-D**2*np.eye(n,dtype=np.int64)),axis=2),axis=1)
  dv=np.max(np.sum(np.abs(v@v.transpose(0,2,1)-D**2*np.eye(n,dtype=np.int64)),axis=2),axis=1)
  assert np.all(du+dv<D**2)
  W=np.array([np.prod(B[:,tuple(i for i,j in P),tuple(j for i,j in P)],axis=1)for P in pla]).T
  nv=np.sum(W<0,axis=1)
  for k in range(len(masks)):
   a,b=F(int(du[k]),D**2),F(int(dv[k]),D**2)
   eps=F(int(err[k]),D)+(a+b+a*b)*F(int(sum(q[k])),D)
   key=(int(nv[k]),tuple(map(int,q[k])))
   if key not in G:G[key]=[0,eps]
   G[key][0]+=1;G[key][1]=max(G[key][1],eps)
 assert sum(x[0]for x in G.values())==1<<len(E) and sum(x[0]for (m,q),x in G.items()if m==0)==1
 print("direct calibration groups",len(G),"maxeps",float(max(x[1]for x in G.values())),flush=True)
 return G,B0,len(pla)
def direct_cal(L,M):
 G,B,Np=exact_open_groups(L,M)
 n=L*M;N=2*n;d=(3*N-int(2*np.count_nonzero(B)))//2;assert 2**(d-1+n+Np)==2**N
 mom,PN,Nb=moment_poly(L,M,False,10);assert PN==Np
 for T in map(F,('0.01','1')):
  beta=1/(4*T);low=[Z]*(Np+1);hi=[Z]*(Np+1)
  for (m,q),(c,eps) in G.items():
   e=(O,O)
   for a in q:
    w=expi(-2*beta*F(a,D));e=mul(e,add((O,O),w))
   shift=F(sum(q),D)-40
   w=mul(e,(expi(beta*(shift-eps))[0],expi(beta*(shift+eps))[1]))
   low[m]=Clo.add(low[m],Clo.multiply(w[0],Dec(c)));hi[m]=Chi.add(hi[m],Chi.multiply(w[1],Dec(c)))
  A=sumi(low,Clo);U=sumi(hi,Chi)
  # Zshift=e^-40β Z_matter; physical multiplicity d−1.
  lo=Clo.add(lni(A)[0],Clo.add(dyad(40*beta,Clo),Clo.multiply(Dec(d-1),L2[0])))
  up=Chi.add(lni(U)[1],Chi.add(dyad(40*beta,Chi),Chi.multiply(Dec(d-1),L2[1])))
  Fr=(dyad(-F(up)/beta,Clo),dyad(-F(lo)/beta,Chi))
  ev=(Clo.divide(sumi([Clo.multiply(Dec(j),x)for j,x in enumerate(low)],Clo),Chi.multiply(Dec(Np),U)),Chi.divide(sumi([Chi.multiply(Dec(j),x)for j,x in enumerate(hi)],Chi),Clo.multiply(Dec(Np),A)))
  est=estimate(mom,Np,Nb,B,beta,gauss_nodes(4),4)
  assert est['rawF'][0]<=Fr[1] and Fr[0]<=est['rawF'][1] # interval overlap as consistency; direct often narrower
  assert est['mean'][0]<=ev[1] and ev[0]<=est['mean'][1]
  print("CAL",L,M,T,"direct F",tuple(map(float,Fr)),"poly F",tuple(map(float,est['rawF'])),"direct mean",tuple(map(float,ev)),"poly mean",tuple(map(float,est['mean'])),flush=True)


def open_graph(L,M):
 n,E,ch,faces,fp,adj=opengeom(L,M,False);B=np.zeros((n,n),dtype=np.int64)
 for i,j,c in E:B[i,j]=1
 return B,[E[k]for k in ch]
direct_cal(5,5)
