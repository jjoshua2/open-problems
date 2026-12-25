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

import numpy as np
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,deque
def dual_ranks(L,M,cyl=False):
 X=list(product(range(L),range(M)));ix={x:i for i,x in enumerate(X)}
 E={(i,ix[a,b]) for i,(x,y) in enumerate(X) for a,b in [(x,y),(x-1,y),(x,y-1)] if (a,b) in ix}
 assert not cyl
 faces=[]
 for x,y in X:
  ac=[(x,y),(x-1,y+1),(x,y+1)];bc=[(x-1,y),(x-1,y+1),(x,y)]
  if all(c in ix for c in ac+bc):
   A=[ix[c]for c in ac];B=[ix[c]for c in bc]
   faces.append(frozenset((A[t],B[t]) for t in range(3))|frozenset((A[(t+1)%3],B[t]) for t in range(3)))
 N=len(faces);I=defaultdict(list)
 for f,S in enumerate(faces):
  assert len(S)==6 and S<=E
  for e in S:I[e].append(f)
 adj=[[]for _ in range(N+1)]
 for e,F0 in I.items():
  assert len(F0) in (1,2)
  a,b=F0 if len(F0)==2 else (F0[0],N);adj[a].append((b,e));adj[b].append((a,e))
 dist={N:0};q=deque([N])
 while q:
  a=q.popleft()
  for b,e in adj[a]:
   if b not in dist:dist[b]=dist[a]+1;q.append(b)
 def paths(f):
  if f==N:yield ()
  else:
   for b,e in adj[f]:
    if dist[b]==dist[f]-1:
     for P in paths(b):yield (e,)+P
 def cover(P):
  A=sorted(set(i for i,j in P));best=None
  for k in range(1<<len(A)):
   AA={a for i,a in enumerate(A) if k>>i&1};BB={j for i,j in P if i not in AA}
   cand=(len(AA)+len(BB),sorted(AA),sorted(BB))
   if best is None or cand<best:best=cand
  return best
 out=[]
 for f in range(N):
  r,A,B,P=min((r,A,B,P) for P in paths(f) for r,A,B in [cover(P)])
  assert all(i in A or j in B for i,j in P)
  assert [len(set(P)&S)%2 for S in faces]==[int(i==f) for i in range(N)]
  out.append((r,P,A,B))
 return out

from math import comb
def pval(p,s):
 x=s*s;v=F(0)
 for a in p[::-1]:v=v*x+a
 return v
def bern_root(p):
 # derivative wrt s on [0,3], t=s/3, polynomial coefficients in t
 n=2*(len(p)-1)-1
 a=[F(0)]*(n+1)
 for j in range(1,len(p)):a[2*j-1]=2*j*p[j]*3**(2*j-1)
 return [sum(a[j]*F(comb(i,j),comb(n,j))for j in range(i+1))for i in range(n+1)]
def subdiv(c):
 a=[c[0]];b=[c[-1]]
 while len(c)>1:
  c=[(x+y)/2 for x,y in zip(c[:-1],c[1:])]
  a.append(c[0]);b.append(c[-1])
 return a,b[::-1]
def tv_cert(p,beta,maxdepth=11):
 @lru_cache(None)
 def tanh(s):
  if not s:return F(0),F(0)
  a,b=map(F,expi(-2*beta*s));return beta*(1-b)/(1+b),beta*(1-a)/(1+a)
 @lru_cache(None)
 def phi(s):return phival(s,beta)[0]
 leaves=0;amb=0
 def rec(a,b,c,d):
  nonlocal leaves,amb
  low=tanh(a)[0]-max(c);high=tanh(b)[1]-min(c);assert low<=high
  if low>=0 or high<=0:
   x=phi(b)[0]-phi(a)[1]-pval(p,b)+pval(p,a)
   y=phi(b)[1]-phi(a)[0]-pval(p,b)+pval(p,a)
   leaves+=1
   return max(F(0),x if low>=0 else -y),y if low>=0 else -x
  if d==maxdepth:
   leaves+=1;amb+=1
   return F(0),(b-a)*max(-low,high)
  c1,c2=subdiv(c);m=(a+b)/2;x=rec(a,m,c1,d+1);y=rec(m,b,c2,d+1)
  return x[0]+y[0],x[1]+y[1]
 a,b=rec(F(0),F(3),bern_root(p),0);assert a<=b
 return a,b,leaves,amb
def cond_exact(mom,Np,p,err,ranks,enumerate_W):
 import math,functools
 U=poly_coeff(mom,p);out=[]
 if enumerate_W:
  den=functools.reduce(math.lcm,[x.denominator for x in U.values()],1)
  A=np.zeros(1<<Np,dtype=object)
  for m,v in U.items():A[m]=int(v*den)
  for j in range(Np):
   V=A.reshape(-1,2,1<<j);x=V[:,0,:].copy();y=V[:,1,:].copy();V[:,0,:]=x+y;V[:,1,:]=x-y
  for i in range(Np):
   V=A.reshape(-1,2,1<<i);D=V[:,1,:]-V[:,0,:]
   out.append((F(int(D.min()),den)-err*ranks[i],F(int(D.max()),den)+err*ranks[i]))
 else:
  for i in range(Np):
   c=-2*U.get(1<<i,F(0));w=2*sum(abs(v) for m,v in U.items() if m.bit_count()>1 and m>>i&1)
   out.append((c-w-err*ranks[i],c+w+err*ranks[i]))
 return out
def p_bound(A):
 out=[]
 for lo,hi in A:
  a=expi(lo)[0];b=expi(hi)[1]
  out.append((Clo.divide(a,Chi.add(O,a)),Chi.divide(b,Clo.add(O,b))))
 return out
def distribution(P,Np):
 a=bernoulli([x[0] for x in P],Clo,True);b=bernoulli([x[1] for x in P],Chi,False)
 tail=[(max(Z,sumi(a[j:],Clo)),min(O,sumi(b[j:],Chi)))for j in range(1,Np+1)]
 mean=(Clo.divide(sumi([x[0]for x in P],Clo),Dec(Np)),Chi.divide(sumi([x[1]for x in P],Chi),Dec(Np)))
 return mean,tail
def qs(tails,Np):
 qlo=max([j+1 for j,q in enumerate(tails)if q[0]>=Dec('.975')],default=0)
 qhi=next((j for j,q in enumerate(tails)if q[1]<=Dec('.025')),Np)
 return [qlo,qhi]
fit_p={"1/100":["0","12131429501/300000000","-16627639787/450000000","24689878727/911250000","-34990691759/2733750000","150584427379/38443359375","-162841190179/207594140625","29637790576/290631796875","-3095991056/373669453125","173446127744/454008385546875","-17318384896/2270041927734375"],"1/20":["0","1162951007/150000000","-4601244131/675000000","1399707442/284765625","-10485116443/4556250000","8975617636/12814453125","-5802767399/41518828125","3160383272/174379078125","-8238122356/5605041796875","3413883776/50445376171875","-1021498112/756680642578125"]}
OD={}
for T in [F(1,100),F(1,20)]:
 beta=1/(4*T)
 P={'GU4':coeffs(GU[4],beta,False),'GU5':coeffs(GU[5],beta,False),'fit10':list(map(F,fit_p[str(T)]))}
 for name,p in P.items():
  lo,hi,l,a=tv_cert(p,beta)
  # round upward rational 1e-5 to shorten downstream exact fraction arithmetic
  bound=F(-((-hi*10**5).numerator//(-hi*10**5).denominator),10**5)
  assert bound>=hi
  OD[str(T),name]=(p,bound)
  print('TV',json.dumps(dict(T=str(T),name=name,lo=float(lo),hi=float(hi),bound=str(bound),leaves=l,ambiguous=a)),flush=True)
for L in [5,7,11]:
 R=dual_ranks(L,L);ranks=[r[0]for r in R]
 print('geometry',L,Counter(ranks),flush=True)
 mom,Np,Nb=moment_poly(L,L,False,10);B=getB(L,L,False);assert Np==Nb==len(R)
 for T in [F(1,100),F(1,20)]:
  beta=1/(4*T);trial=Ztrial(B,beta)
  choices=[(GU[4],RL[4]),(GU[5],RL[5])] if L==5 else [(GU[4],RL[4]),(OPT[L,L,False],RL[4])]
  old=None
  for u,l in choices:
   s=certify_thermal(mom,Np,Nb,B,beta,u,l,trial,False)
   if old is None:old=s
   else:old={**old,'mean':combine(old['mean'],s['mean']),'tails':[combine(a,b)for a,b in zip(old['tails'],s['tails'])]}
  base=old['mean'];bt=old['tails'];baseq=qs(bt,Np);P=[(Z,O)]*Np
  stats={}
  for name in ['GU4','GU5','fit10']:
   p,e=OD[str(T),name]
   A=cond_exact(mom,Np,p,e,ranks,L==5);Q=p_bound(A);P=[combine(a,b)for a,b in zip(P,Q)]
   mean,tail=distribution(Q,Np);stats[name]=list(map(str,mean))
  mean,tail=distribution(P,Np)
  rt=[combine(a,b)for a,b in zip(bt,tail)];m=combine(base,mean);m=combine(m,(Clo.divide(sumi([x[0]for x in rt],Clo),Dec(Np)),Chi.divide(sumi([x[1]for x in rt],Chi),Dec(Np))))
  print('RESULT',json.dumps(dict(L=L,T=str(T),base_mean=list(map(str,base)),base_q95=baseq,new_mean=list(map(str,m)),new_q95=qs(rt,Np),base_tails=[list(map(str,x))for x in bt],new_tails=[list(map(str,x))for x in rt],conditional_mean=stats,rank_hist=dict(Counter(ranks)),P=[list(map(str,x))for x in P])),flush=True)
