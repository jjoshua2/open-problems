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
# exact Hermite interpolation using independent Lagrange formula.
def add(a,b):
 n=max(len(a),len(b));return [(a[i]if i<len(a)else 0)+(b[i]if i<len(b)else 0)for i in range(n)]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def hermite(nodes):
 X=[s*s for s in nodes];p=[F(0)]
 for i,x in enumerate(X):
  L=[F(1)]
  for j,y in enumerate(X):
   if i!=j:L=mul(L,[-y/(x-y),1/(x-y)])
  d=sum(j*c*x**(j-1)for j,c in enumerate(L)if j)
  H=[nodes[i]+2*nodes[i]*d*x-x/(2*nodes[i]),-2*nodes[i]*d+1/(2*nodes[i])]
  p=add(p,mul(mul(L,L),H))
 for x,s in zip(X,nodes):
  assert sum(c*x**i for i,c in enumerate(p))==s and sum(i*c*x**(i-1)for i,c in enumerate(p)if i)==1/(2*s)
 return p
def trial(B):
 n=len(B);Q=1<<34
 u,s,v=np.linalg.svd(B.astype(float));U=np.vectorize(int,otypes=[object])(np.rint(u*Q));V=np.vectorize(int,otypes=[object])(np.rint(v*Q))
 I=np.eye(n,dtype=object);du=max(sum(abs(int(x))for x in r)for r in U.T@U-Q*Q*I)
 dv=max(sum(abs(int(x))for x in r)for r in V@V.T-Q*Q*I)
 num=sum(int(x)for x in (B*(U@V)).ravel());assert num>0
 return F(num,Q*Q+du+dv)
import json,gzip
from collections import Counter
from fractions import Fraction as F
from decimal import Decimal as D
import prior_thermal as a
# Independent Hermite/Radau basis polynomials: L_i^2, multiplied by x/xi for Radau.
# Exact coefficient interval using individual scalar enclosure and directional grid.
def hcoeff(nodes,beta,lo):
 X=[s*s for s in nodes];terms=[]
 for i,x in enumerate(X):
  l=[F(1)]
  for j,y in enumerate(X):
   if i!=j:l=mul(l,[-y/(x-y),1/(x-y)])
  b=mul(l,l)
  if lo:b=mul(b,[F(0),1/x])
  d=sum(k*v*x**(k-1) for k,v in enumerate(b) if k)
  vb=mul(b,[1+d*x,-d]);db=mul(b,[-x,F(1)])
  v,dv=a.phival(nodes[i],beta);terms.extend([(vb,v),(db,dv)])
 if lo:
  p=[F(1)]
  for x in X:
   p=mul(p,[F(1),-1/x]);p=mul(p,[F(1),-1/x])
  terms.append((p,tuple(map(F,a.L2))))
 n=2*len(X)+int(lo)
 p=[]
 for j in range(n):
  z=sum(b[j]*v[int((b[j]<0)==lo)] for b,v in terms if j<len(b)) # lo: positive lower index0, negative upper1; upper reverse
  # correction expression above positive lo gives int(False==True)=0; positive upper int(False==False)=1
  zz=z*10**30;p.append(F(zz.numerator//zz.denominator if lo else -((-zz.numerator)//zz.denominator),10**30))
 assert p==a.coeffs(nodes,beta,lo)
 return p
def alloc_alt(poly,alloc,beta,np_,nb):
 orig=dict(poly);res=dict(poly);pos={s for s in orig if s and orig[s]>0};neg={s for s in orig if s and orig[s]<0}
 used=0;sp=F(0)
 for s,u,v,g in alloc:
  s,u,v=map(int,(s,u,v));assert s==u^v and s and u and v and u!=v
  if s not in neg or u not in pos or v not in pos:continue
  z=min(F(g)*beta,-res[s],res[u],res[v]);assert z>=0
  if z:
   res[s]+=z;res[u]-=z;res[v]-=z;sp+=z;used+=1
  assert res[s]<=0 and res[u]>=0 and res[v]>=0
 delta=[2*res.get(1<<i,F(0)) for i in range(nb)]
 # all non-singleton negative residual assigned once to every subset bit. original signed singleton retained once.
 for s in neg:
  if s.bit_count()>1:
   assert res[s]<=0
   for i in range(nb):
    if s>>i&1:delta[i]+=2*res[s]
 assert min(delta[:np_])>0
 return sum(orig.values()),delta,used,sp
def poly(mom,p):
 c=Counter()
 for m,b in zip(mom,p):
  for s,v in m.items():c[s]+=v*b
 return c
def dp(C,delta,N,l):
 # reversed sorted sequence, coefficient recurrence with direct adjacent term sum
 ctx=a.Clo if l else a.Chi; k=0 if l else 1
 arr=[D(1)]
 for x in sorted(delta[:N],reverse=True):
  w=a.expi(-x)[k]
  arr=[ctx.add(arr[j] if j<len(arr) else D(0),ctx.multiply(w,arr[j-1]) if j else D(0)) for j in range(len(arr)+1)]
 c=a.expi(C)[k]
 if len(delta)>N:c=ctx.multiply(c,ctx.add(D(1),a.expi(-delta[N])[k]))
 return [ctx.multiply(c,v) for v in arr]
def exactratio(tl,th,cl,ch):
 return a.Clo.divide(tl,a.Chi.add(tl,ch)),a.Chi.divide(th,a.Clo.add(th,cl))
def qtile(t,N):
 l=max([i for i,(v,w) in enumerate(t,1) if v>=D('.975')],default=0)
 h=min([i-1 for i,(v,w) in enumerate(t,1) if w<=D('.025')],default=N)
 c=min([i-1 for i,(v,w) in enumerate(t,1) if w<=D('.05')],default=N)
 return [l,h],c
old=json.load(open('prior_thermal.json'));pair=json.load(open('prior_paired.json'));ground=json.load(gzip.open('ground_allocation.json.gz','rt'));expected=json.load(open('results.json'))
for oo in old:
 L,M,C=oo['L'],oo['M'],oo['cyl'];n,mom,Np,Nb,B=moments(L,M,C,10);amp=a.moment_poly(L,M,C,10);assert mom==amp[0] and (Np,Nb)==amp[1:]
 E=sum(map(int,B.ravel()));d=(6*n-2*E)//2;assert Nb+n+d-1==2*n and Nb==E-2*n+1 and d>0
 print('independent full moment map',L,M,C, [len(x) for x in mom],flush=True)
 for o in oo['rows'][:6]:
  T=F(o['T_spin']);beta=1/(4*T);pL=hcoeff(a.RL[4],beta,True);pl=poly(mom,pL);CL=sum(pl.values());dl=[2*pl.get(1<<i,F(0)) for i in range(Nb)]
  for s,v in pl.items():
   if s.bit_count()>1 and v>0:
    for i in range(Nb):
     if s>>i&1:dl[i]+=2*v
  A=dp(CL,dl,Np,True);A[0]=max(A[0],a.expi(a.Ztrial(B,beta))[0])
  U=None;tr=[]
  for r in ground:
   if (r['L'],r['M'],r['cyl'])!=(L,M,C):continue
   p=hcoeff(list(map(F,r['nodes'])),beta,False);q=poly(mom,p);CU,du,used,spent=alloc_alt(q,r['alloc'],beta,Np,Nb)
   v=dp(CU,du,Np,False);U=v if U is None else list(map(min,U,v))
   tr.append(dict(degree=2*r['k']-1,allocation_count=used,spent=str(spent),min_dU=str(min(du[:Np])),max_dU=str(max(du[:Np]))))
  assert all(x<=y for x,y in zip(A,U))
  new=[exactratio(a.sumi(A[j:],a.Clo),a.sumi(U[j:],a.Chi),a.sumi(A[:j],a.Clo),a.sumi(U[:j],a.Chi))for j in range(1,Np+1)]
  older=[tuple(map(D,r)) for r in o['tail_P_count_ge']]
  pm=tuple(map(D,o['mean_flux_fraction']))
  pp=next((p for p in pair if p['L']==L and F(p['T'])==T),None) if not C else None
  if pp:older=[(max(x[0],D(y[0])),min(x[1],D(y[1])))for x,y in zip(older,pp['new_tails'])];pm=(max(pm[0],D(pp['mean'][0])),min(pm[1],D(pp['mean'][1])))
  new=[(max(x[0],y[0]),min(x[1],y[1]))for x,y in zip(new,older)]
  assert all(x<=y for x,y in new)
  q,t=qtile(new,Np);oq,ot=qtile(older,Np);r=next(r for r in expected if r['L']==L and F(r['T'])==T)
  assert tr==r['trace'] and q==r['new_joint'] and t==r['new_cap95'] and oq==r['prior_joint'] and ot==r['prior_cap95']
  # Same exact proof with different DP rounding; endpoints differ by at most last 41 decimal digits (conservative dominant threshold unchanged).
  exp=[tuple(map(D,y))for y in r['tail_P_count_ge']]
  assert max(abs(F(v)-F(w)) for xx,yy in zip(new,exp)for v,w in zip(xx,yy))<F(1,10**40)
  ml=max(pm[0],a.Clo.divide(a.sumi([x[0]for x in new],a.Clo),D(Np)));mh=min(pm[1],a.Chi.divide(a.sumi([x[1]for x in new],a.Chi),D(Np)))
  assert max(abs(F(v)-F(w))for v,w in zip((ml,mh),r['new_mean']))<F(1,10**40)
  print('alternate',L,T,'old',oq,ot,'new',q,t,'mean upper',mh,'all trace match',flush=True)
print('ALT PASS all18')
