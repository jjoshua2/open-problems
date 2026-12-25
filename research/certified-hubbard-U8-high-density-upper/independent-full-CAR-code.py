import sys,math,itertools,collections,time,hashlib,json,os
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh,LinearOperator
from fractions import Fraction as F
from functools import lru_cache
def hop(x,a,b):
 a,b=sorted((a,b))
 if not ((x>>a^x>>b)&1):return None
 m=((1<<b)-1)^((1<<(a+1))-1)
 return x^(1<<a)^(1<<b),-(-1)**((x&m).bit_count())
def local_unitary(q,p):
 assert p==0
 A=[[F(0)for j in range(16)]for i in range(16)]
 D=lambda x:sum(((x>>j)&1)*((x>>(j+2))&1)for j in range(2))
 for x in range(16):
  for spin in (0,2):
   h=hop(x,spin,spin+1)
   if h:
    y,z=h;A[y][x]=F((D(x)-D(y))*z)
 assert all(A[i][j]==-A[j][i]for i in range(16)for j in range(16))
 T=[[F(i==j)-q*A[i][j]for j in range(16)]+[F(i==j)+q*A[i][j]for j in range(16)]for i in range(16)]
 for k in range(16):
  p=next(i for i in range(k,16)if T[i][k]);T[k],T[p]=T[p],T[k];z=T[k][k];T[k]=[v/z for v in T[k]]
  for i in range(16):
   if i!=k:
    z=T[i][k];T[i]=[a-z*b for a,b in zip(T[i],T[k])]
 V=[t[16:]for t in T]
 assert all(sum(V[k][i]*V[k][j]for k in range(16))==int(i==j)for i in range(16)for j in range(16))
 assert all(not V[i][j] or ((i&3).bit_count()==(j&3).bit_count()and (i>>2).bit_count()==(j>>2).bit_count())for i in range(16)for j in range(16))
 return V
def embed(W,n,i,j):
 ids=[i,j,n+i,n+j];rest=[k for k in range(2*n)if k not in ids]
 cols=[]
 for x in range(1<<(2*n)):
  s=bitextract(x,ids);t=bitextract(x,rest);old=inversion([k for k in ids+rest if x>>k&1]);r=x^sum(1<<k for z,k in enumerate(ids)if s>>z&1);c=[]
  for u in range(16):
   if W[u][s]:
    y=r|sum(1<<k for z,k in enumerate(ids)if u>>z&1);new=inversion([k for k in ids+rest if y>>k&1]);c.append((y,old*new*W[u][s]))
  assert sum(v*v for _,v in c)==1;cols.append(c)
 return cols
from itertools import combinations,product
def sector(N,k,edges):
 a=[sum(1<<i for i in c)for c in combinations(range(N),k)];ix={s:i for i,s in enumerate(a)};r=[];c=[];v=[]
 for i,s in enumerate(a):
  for u,w in edges:
   if ((s>>u)^(s>>w))&1:
    t=s^(1<<u)^(1<<w);lo=min(u,w);hi=max(u,w);sign=(-1)**((s&((1<<hi)-(1<<(lo+1)))).bit_count()+1);r.append(ix[t]);c.append(i);v.append(sign)
 return a,coo_matrix((v,(r,c)),shape=(len(a),len(a)),dtype=np.int64).tocsr()
def bitextract(x,ids):return sum(((x>>j)&1)<<i for i,j in enumerate(ids))
def inversion(xs):return (-1)**sum(x>y for i,x in enumerate(xs)for y in xs[i+1:])
def split(x,ids,rest):
 a=bitextract(x,ids);b=bitextract(x,rest);order=[j for j in ids+rest if x>>j&1];return a,b,inversion(order)
def trial(X,Y,e):
 N=X*Y;edges=[(i*Y+j,(i+1)*Y+j)for i in range(X-1)for j in range(Y)]+[(i*Y+j,i*Y+j+1)for i in range(X)for j in range(Y-1)]
 a,A=sector(N,e//2,edges);b,B=sector(N,e-e//2,edges);D=8*np.array([[int(s&t).bit_count()for t in b]for s in a],dtype=np.int64)
 def H(v):return A@v+(B@v.T).T+D*v
 v=np.sin(np.arange(D.size)+1.)
 E,V=eigsh(LinearOperator((D.size,D.size),matvec=lambda v:H(v.reshape(D.shape)).ravel(),dtype=np.float64),k=1,which='SA',v0=v,tol=1e-9,maxiter=600)
 assert np.all(np.isfinite(V)) and np.max(np.abs(V))<=1.0001
 q=np.rint(V[:,0].reshape(D.shape)*2**24).astype(np.int64);norm=int(np.sum(q*q));assert 0<norm<2**49
 # Integer contractions: absolute term sum <= (8N+4N)*norm < 2^57 by triangle/Cauchy-Schwarz.
 assert (A!=A.T).nnz==0 and (B!=B.T).nnz==0 and 12*N*norm<2**62
 print('q sha256',hashlib.sha256(q.astype('<i8').tobytes()).hexdigest(),flush=True)
 num=int(np.sum(q*H(q)));print('block',X,Y,e,'state norm',norm,'numerator',num,'bare upper',float(F(num,norm*N)),flush=True)
 return N,a,b,q,norm,num
def engine(X,Y,e,axis):
 N,a,b,q,D,num=trial(X,Y,e);cell=(2*X,Y)if e%2 else (X,Y)
 # all cell translations of block with alternating spin for odd e.
 def blk(p):return p[0]//X,p[1]//Y
 def local(p):return (p[0]%X)*Y+p[1]%Y
 def partner(p):
  ax=axis
  if ax==2:ax=0 if p[0]%X in (0,X-1) else 1
  z=p[ax];L=(X,Y)[ax];m=z%L
  if m not in [0,L-1]:return None
  t=list(p);t[ax]+=(-1 if m==0 else 1);return tuple(t)
 for p in product(range(-1,2*cell[0]+1),range(-1,2*cell[1]+1)):
  z=partner(p)
  if z is not None:assert partner(z)==p and abs(z[0]-p[0])+abs(z[1]-p[1])==1 and blk(z)!=blk(p)
  for s in [(cell[0],0),(0,cell[1])]:
   u=(p[0]+s[0],p[1]+s[1]);v=partner(u)
   assert v==(None if z is None else (z[0]+s[0],z[1]+s[1]))
 checked=set()
 @lru_cache(None)
 def rho_block(ids,swap):
  aa,bb,qq=(b,a,q.T)if swap else(a,b,q)
  modes=list(ids)+[N+i for i in ids];rest=[i for i in range(2*N)if i not in modes];dim=1<<len(modes)
  # selected+rest order separately up/down permits factored extraction, but selected down must precede rest up.
  lu=list(ids);ru=[i for i in range(N)if i not in lu]
  sa=[split(x,lu,ru)for x in aa];sb=[split(x,lu,ru)for x in bb]
  u,r,s=map(np.array,zip(*sa));v,t,h=map(np.array,zip(*sb))
  rr=np.unique(r,return_inverse=True)[1];tt=np.unique(t,return_inverse=True)[1];nt=int(tt.max())+1
  col=rr[:,None]*nt+tt[None,:];row=u[:,None]+(v[None,:]<<len(ids))
  parity=np.array([int(i).bit_count()%2 for i in r]);pv=np.array([int(i).bit_count()%2 for i in v])
  sign=s[:,None]*h[None,:]*(1-2*parity[:,None]*pv[None,:])
  mat=np.zeros((dim,(int(rr.max())+1)*nt),dtype=np.int64);mat[row,col]=qq*sign
  R=mat@mat.T
  assert int(np.trace(R))==D and np.array_equal(R,R.T)
  # Independent exact full-bit packing witness, one representative per spin-swap and selected size.
  if (len(ids),swap) not in checked:
   direct={};nm=len(modes)
   for ia,up in enumerate(aa):
    for ib,dn in enumerate(bb):
     z=int(qq[ia,ib]);x=up|(dn<<N)
     if not z:continue
     a0,r0,sg=split(x,modes,rest)
     if r0 not in direct:direct[r0]=np.zeros(dim,dtype=np.int64)
     direct[r0][a0]=z*sg
   B0=np.stack(list(direct.values()),axis=1);R0=B0@B0.T
   assert np.array_equal(R0,R);checked.add((len(ids),swap));print('direct CAR partial trace passes',len(ids),swap,flush=True)
  return R
 @lru_cache(None)
 def rho(sites):
  by=collections.defaultdict(list)
  for i,p in enumerate(sites):by[blk(p)].append(i)
  modes=[];R=np.ones((1,1),dtype=object);den=1;n=len(sites)
  for b,idx in sorted(by.items()):
   B=rho_block(tuple(local(sites[i])for i in idx),bool(e%2 and b[0]%2));R=np.kron(B,R);den*=D;modes+=idx+[n+i for i in idx]
  order=[];signs=[]
  for s in range(1<<(2*n)):
   old=[modes[i]for i in range(2*n)if s>>i&1];order.append(sum(1<<i for i in old));signs.append(inversion(old))
  T=np.zeros_like(R)
  for i,x in enumerate(order):
   for j,y in enumerate(order):T[x,y]=int(R[i,j])*signs[i]*signs[j]
  assert int(np.trace(T))==den
  return T,den
 terms=[];allbare=F(0);count=collections.Counter()
 for p in product(range(cell[0]),range(cell[1])):
  for typ,r in [('D',None),('K',(p[0]+1,p[1])),('K',(p[0],p[1]+1))]:
   endpoints=[p]+([]if r is None else [r]);gs=sorted({tuple(sorted((a,partner(a))))for a in endpoints if partner(a) is not None})
   sites=tuple(sorted(set(endpoints)|{a for ab in gs for a in ab}));n=len(sites);d=1<<(2*n);assert n<=4
   count[typ]+=1
   R,den=rho(sites);gidx=[tuple(sites.index(a)for a in ab)for ab in gs];i=sites.index(p);j=None if r is None else sites.index(r);hs=[]
   for x in range(d):
    if typ=='D':
     v=8*((x>>i)&1)*((x>>(i+n))&1)
     if v:hs.append((x,x,v))
    else:
     for spin in (0,n):
      a0,b0=i+spin,j+spin;h=hop(x,a0,b0)
      def carhop(x,a,b):
       out=[]
       for u,v in ((a,b),(b,a)):
        if x>>u&1 and not x>>v&1:
         y=x^(1<<u);sg=(-1)**((x&((1<<u)-1)).bit_count()+(y&((1<<v)-1)).bit_count());out.append((y|(1<<v),-sg))
       return out[0]if out else None
      assert h==carhop(x,a0,b0)
      if h:hs.append((h[0],x,h[1]))
   bare=F(sum(int(R[x,y])*v for y,x,v in hs),den)
   allbare+=bare
   if gs:terms.append((n,gidx,R,den,hs,bare))
 assert count=={'D':cell[0]*cell[1],'K':2*cell[0]*cell[1]} and allbare/(cell[0]*cell[1])==F(num,D*N)
 # Independently check exact finite torus bond and gate coverage, modulo seams.
 for A0,B0 in [(cell[0]*3,cell[1]*3),(cell[0]*4,cell[1]*3)]:
  sites0=set(product(range(A0),range(B0)));canon=lambda p:(p[0]%A0,p[1]%B0)
  b0=set();g0=set();nocc=0
  for p in sites0:
   for d0 in ((1,0),(0,1)):b0.add(tuple(sorted((p,canon((p[0]+d0[0],p[1]+d0[1]))))))
   v=partner(p)
   if v is not None:g0.add(tuple(sorted((p,canon(v)))));nocc+=1
  assert len(b0)==2*A0*B0 and len(g0)*2==nocc and nocc==len({p for ab in g0 for p in ab})
  assert A0*B0*e%(2*N)==0
 print('terms',len(terms),'cell',cell,'axis',axis,flush=True)
 def evaluate(qv,exact=False):
  W=local_unitary(F(qv),F(0));res=F(num,D*N)
  # the bare block energy includes all intra-block terms. For gates, add their exact expectation differences.
  for n,gidx,R,den,hs,bare in terms:
   d=1<<(2*n);cols=[[(i,F(1))]for i in range(d)]
   for i,j in gidx:
    Wc=embed(W,n,i,j);new=[]
    for col in cols:
     a=collections.defaultdict(F)
     for k,u in col:
      for t,v in Wc[k]:a[t]+=u*v
     new.append([(k,v)for k,v in a.items()if v])
    cols=new
   trans=[[]for _ in range(d)]
   for i,col in enumerate(cols):
    assert sum(v*v for _,v in col)==1
    for j,v in col:trans[j].append((i,v))
   ev=F(0)
   for y,x,h in hs:
    for k,v in trans[y]:
     for l,w in trans[x]:
      z=int(R[l,k])
      if z:ev+=h*v*w*z
   res+=(ev/den-bare)/(cell[0]*cell[1])
  print('axis',axis,'q',qv,'upper',float(res),str(res)if exact else '',flush=True);return res
 assert evaluate(F(0))==F(num,D*N)
 return evaluate

# Independent CAR and exact local density contraction. Original trial only
# proposes q; all other calculations below independent of source engine.
from math import lcm
def car(x,a,b):
 # -c^dag_a c_b - c^dag_b c_a, explicit action in fixed mode order
 for i,j in ((a,b),(b,a)):
  if (x>>i)&1 and not ((x>>j)&1):
   z=x^(1<<i);sg=(-1)**((x&((1<<i)-1)).bit_count()+(z&((1<<j)-1)).bit_count())
   return z|(1<<j),-sg
 return None
def parity_arr(x):
 # vectorized exact parity of up to 24-bit integer occupation masks
 z=x.copy()
 for k in [16,8,4,2,1]:z^=z>>k
 return z&1
def reord(x,modes,rest):
 a=0;b=x;z=0
 M=sum(1<<i for i in modes)
 for k,i in enumerate(modes):
  if x>>i&1:
   a|=1<<k
   z+= (x&(((1<<i)-1)^(((1<<i)-1)&M))).bit_count()
 # selected list may unsorted; account inversions within it
 z+=sum((x>>i&1)*(x>>j&1)for k,i in enumerate(modes)for j in modes[k+1:]if i>j)
 return a,x&~M,(-1)**z
def checkblock(X,Y,e,axis):
 N,a,b,q,D,num=trial(X,Y,e)
 # Exact norm before trusting any int64 sum
 DN=sum(int(x)*int(x) for x in q.flat);assert DN==D and 0<DN<2**49
 # independently construct both spin sector hopping matrices using explicit CAR
 edges=[(i*Y+j,(i+1)*Y+j)for i in range(X-1)for j in range(Y)]+[(i*Y+j,i*Y+j+1)for i in range(X)for j in range(Y-1)]
 def hopmat(words):
  ix={x:i for i,x in enumerate(words)};r=[];c=[];v=[]
  for j,x in enumerate(words):
   for i,k in edges:
    h=car(x,i,k)
    if h is not None:r.append(ix[h[0]]);c.append(j);v.append(h[1])
  A=coo_matrix((v,(r,c)),shape=(len(words),)*2,dtype=np.int64).tocsr()
  assert (A-A.T).nnz==0
  return A
 K1=hopmat(a);K2=hopmat(b);Dbl=np.array([[8*(x&y).bit_count()for y in b]for x in a],dtype=np.int64)
 assert 12*N*DN<2**62 and 12*N*int(np.max(abs(q)))<2**62
 Q=K1@q+(K2@q.T).T+Dbl*q
 assert num==sum(int(x)*int(y)for x,y in zip(q.flat,Q.flat))
 cell=(2*X,Y)if e%2 else (X,Y)
 def block(p):return p[0]//X,p[1]//Y
 def loc(p):return p[0]%X*Y+p[1]%Y
 def part(p):
  x,y=p
  if axis==0 or (axis==2 and x%X in [0,X-1]):
   if x%X==0:return(x-1,y)
   if x%X==X-1:return(x+1,y)
   return None
  if y%Y==0:return(x,y-1)
  if y%Y==Y-1:return(x,y+1)
  return None
 # independent torus geometry: all unordered nearest-pair by differences
 for fx,fy in [(3,4),(4,3)]:
  L,W=cell[0]*fx,cell[1]*fy;P=list(product(range(L),range(W)));bond=set()
  for u,v in combinations(P,2):
   dx=min((u[0]-v[0])%L,(v[0]-u[0])%L);dy=min((u[1]-v[1])%W,(v[1]-u[1])%W)
   if dx+dy==1:bond.add((u,v))
  assert len(bond)==2*L*W
  gates=set();used=set()
  for p in P:
   t=part(p)
   if t is None:continue
   v=(t[0]%L,t[1]%W);assert tuple(sorted((p,v))) in bond
   t0=part(v);assert (t0[0]%L,t0[1]%W)==p
   if p<v:assert p not in used and v not in used;used.update([p,v]);gates.add((p,v))
  counts=[0,0]
  for x,y in product(range(0,L,X),range(0,W,Y)):
   swap=e%2 and ((x//X)%2)
   counts[0]+=(e-e//2) if swap else e//2;counts[1]+=e//2 if swap else(e-e//2)
  assert counts[0]==counts[1]==F(e*L*W,2*N)
 @lru_cache(None)
 def red(ids,sw):
  # independent full occupation vector and vectorized exact permutation parity
  aa=np.asarray(b if sw else a,dtype=np.int64);bb=np.asarray(a if sw else b,dtype=np.int64);qq=q.T if sw else q
  x=(aa[:,None]|(bb[None,:]<<N)).ravel()
  amps=qq.ravel()
  modes=list(ids)+[N+i for i in ids];M=sum(1<<i for i in modes)
  row=np.zeros_like(x);sg=np.zeros_like(x)
  for k,i in enumerate(modes):
   bit=(x>>i)&1;row|=bit<<k
   sg^=bit*parity_arr(x&(((1<<i)-1)&~M))
   for j in modes[k+1:]:
    if j<i:sg^=bit*((x>>j)&1)
  rest=x&~M;_,col=np.unique(rest,return_inverse=True)
  assert len(np.unique((row*(int(col.max())+1)+col)))==len(x)
  A=np.zeros((1<<len(modes),int(col.max())+1),dtype=np.int64);A[row,col]=amps*(1-2*sg)
  # each exact dot product absolute partial sum <= norm
  R=A@A.T;assert int(np.trace(R))==DN and np.array_equal(R,R.T)
  return R
 @lru_cache(None)
 def density(sites):
  n=len(sites);B=collections.defaultdict(list)
  for i,p in enumerate(sites):B[block(p)].append(i)
  R=np.ones((1,1),dtype=object);modes=[];den=1
  for (bx,by),idx in sorted(B.items()):
   R=np.kron(red(tuple(loc(sites[i])for i in idx),bool(e%2 and bx%2)),R);den*=DN
   modes+=idx+[n+i for i in idx]
  order=[];sg=[]
  for z in range(1<<(2*n)):
   occ=[modes[k]for k in range(2*n)if z>>k&1]
   order.append(sum(1<<i for i in occ));sg.append((-1)**sum(a>b for k,a in enumerate(occ)for b in occ[k+1:]))
  assert len(set(order))==len(order)
  T=np.empty_like(R)
  for i,x in enumerate(order):
   for j,y in enumerate(order):T[x,y]=int(R[i,j])*sg[i]*sg[j]
  assert int(np.trace(T))==den
  return T,den
 W=local_unitary(F(1,25),F(0));wd=lcm(*(v.denominator for row in W for v in row));WI=[[int(v*wd)for v in row]for row in W]
 @lru_cache(None)
 def embed_alt(n,i,j):
  modes=[i,j,n+i,n+j];rest=[k for k in range(2*n)if k not in modes];d=1<<(2*n);out=[]
  for x in range(d):
   u,r,sp=reord(x,modes,rest);col={}
   for v in range(16):
    if not WI[v][u]:continue
    y=r|sum(1<<k for a,k in enumerate(modes)if v>>a&1);_,_,sq=reord(y,modes,rest)
    col[y]=sp*sq*WI[v][u]
   assert sum(v*v for v in col.values())==wd*wd
   out.append(col)
  # independent full cone CAR generator, no embedding parity formula assumed.
  # (25I−A) U = wd*(25I+A). Verify every column exactly.
  A=[]
  for x in range(d):
   row={};DX=((x>>i)&1)*((x>>(n+i))&1)+((x>>j)&1)*((x>>(n+j))&1)
   for s in (0,n):
    h=car(x,i+s,j+s)
    if h is not None:
     y,k=h;DY=((y>>i)&1)*((y>>(n+i))&1)+((y>>j)&1)*((y>>(n+j))&1)
     if DX!=DY:row[y]=k*(DX-DY)
   A.append(row)
  for x,col in enumerate(out):
   lhs=collections.defaultdict(int)
   for y,z in col.items():
    lhs[y]+=25*z
    for k,v in A[y].items():lhs[k]-=v*z
   rhs={k:wd*v for k,v in A[x].items()};rhs[x]=25*wd
   assert {k:v for k,v in lhs.items()if v}==rhs
  return out
 def dress(R,n,ii,jj):
  U=embed_alt(n,ii,jj);d=len(U);A=np.zeros((d,d),dtype=object);B=np.zeros_like(A)
  for x,col in enumerate(U):
   for y,z in col.items():A[y,:]+=z*R[x,:]
  for x,col in enumerate(U):
   for y,z in col.items():B[:,y]+=z*A[:,x]
  assert np.array_equal(B,B.T) and int(np.trace(B))==wd**2*int(np.trace(R))
  return B
 total=F(0);count=0;gcounts=collections.Counter()
 for p in product(range(cell[0]),range(cell[1])):
  for typ,t in [('D',None),('K',(p[0]+1,p[1])),('K',(p[0],p[1]+1))]:
   end=[p]+([]if t is None else [t]);g=sorted({tuple(sorted((a,part(a))))for a in end if part(a)is not None})
   sites=tuple(sorted(set(end)|{a for b in g for a in b}));n=len(sites);R,den=density(sites);gcounts[len(g)]+=1
   for aa0,bb0 in g:R=dress(R,n,sites.index(aa0),sites.index(bb0));den*=wd**2
   i=sites.index(p);j=None if t is None else sites.index(t);num0=0
   for x in range(1<<(2*n)):
    if typ=='D':num0+=8*((x>>i)&1)*((x>>(n+i))&1)*int(R[x,x])
    else:
     for s in (0,n):
      h=car(x,i+s,j+s)
      if h is not None:num0+=h[1]*int(R[x,h[0]])
   total+=F(num0,den);count+=1
 assert count==3*cell[0]*cell[1]
 E=total/(cell[0]*cell[1]);up=F(-((-E*10**6)//1),10**6)
 print("ALT EXACT",X,Y,e,axis,"qnorm",DN,"all terms",count,"gate counts",dict(gcounts),"fraction",E,"upper",up,flush=True)
 expected={(3,4,9,2):F(-794812,10**6),(2,5,8,0):F(-705113,10**6),(2,4,7,0):F(-580227,10**6)}
 assert up<=expected[X,Y,e,axis]
for X,Y,e,axis in [(2,4,7,0),(2,5,8,0),(3,4,9,2)]:checkblock(X,Y,e,axis)
