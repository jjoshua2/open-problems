import itertools as it,math,hashlib,json,re,time,resource
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from scipy.linalg import qr,cholesky,solve_triangular
from scipy import sparse
start=time.monotonic()
masks=[m for m in range(64) if m.bit_count()==3]
occ=lambda m:tuple(i for i in range(6) if m>>i&1)
ps=list(tuple((a+s*i)%6 for i in range(6)) for a in range(6) for s in [-1,1])
def pstate(n,p):return tuple(n[p.index(i)] for i in range(6))
def pmask(m,p):return sum(1<<p[i] for i in occ(m))
adj={}
for m in masks:
 adj[m]=[]
 for a in occ(m):
  for b in [(a-1)%6,(a+1)%6]:
   if m>>b&1:continue
   u=m^(1<<a);v=u^(1<<b)
   sign=(-1)**((m&((1<<a)-1)).bit_count()+(u&((1<<b)-1)).bit_count())
   assert sign==1
   adj[m].append(v)
 assert all(m in [v^(1<<a)^(1<<b) for a in occ(v) for b in [(a-1)%6,(a+1)%6] if not(v>>b&1)] for v in adj[m])
assert sum(map(len,adj.values()))==72
assert len({pmask(m,p) for m in masks for p in ps})==20
for m in masks:
 for p in ps:assert sorted(pmask(v,p) for v in adj[m])==sorted(adj[pmask(m,p)])
@lru_cache(None)
def weak(n,r):
 if n==0:return ((),) if r==0 else ()
 return tuple((a,)+b for a in range(r+1) for b in weak(n-1,r-a))
def tuples(r,exact):return weak(6,r) if exact else tuple(sorted(it.chain.from_iterable(weak(6,d) for d in range(r+1))))
def orbit(r,exact):
 ts=tuples(r,exact);look={};reps=[];size=[]
 for m in masks:
  for n in ts:
   if (m,n) in look:continue
   o={(pmask(m,p),pstate(n,p)) for p in ps};assert (m,n)==min(o)
   j=len(reps);reps.append((m,n));size.append(len(o))
   for v in o:assert v not in look;look[v]=j
 return look,reps,np.array(size)
L,R,S=orbit(6,False);N=len(R);assert (len(L),N)==(18480,1622)
full=[];rel=[];last=0
for d in range(10):
 # independent Burnside fixed state count, permutation invariance direct physical enumeration
 n=sum(sum(pmask(m,p)==m for m in masks)*sum(pstate(t,p)==t for t in weak(6,d)) for p in ps)
 assert n%12==0;full.append(n//12);rel.append(n//12-last);last=n//12
assert full==[3,12,40,102,224,440,801,1360,2200,3408] and sum(rel[:7])==801
print('independent Burnside',full,rel,flush=True)
f=math.factorial;fact=lambda n:math.prod(f(x) for x in n)
sha=lambda a:hashlib.sha256(np.asarray(a,dtype='<i8').tobytes(order='C')).hexdigest()
def guard(A):
 assert np.all(np.isfinite(A));assert np.max(abs(A),initial=0)<2.**200
 assert np.min(abs(A),where=A!=0,initial=2.**200)>2.**-200
def fu(A):
 guard(A);x=F.from_float(float(np.sum(A*A)))/(1-F(1,2**25));v=math.sqrt(float(x))
 while F.from_float(v)**2<x:v=math.nextafter(v,math.inf)
 return F.from_float(v)
# Independent integer polynomial substitution P_d applies x_i -> 6*x_i - sum_j x_j, no normal-order code.
@lru_cache(None)
def poly(n):
 if not sum(n):return {(0,)*6:1}
 i=next(i for i in range(6) if n[i]);m=list(n);m[i]-=1;out={}
 for t,c in poly(tuple(m)).items():
  for j in range(6):
   a=list(t);a[j]+=1;a=tuple(a)
   out[a]=out.get(a,0)+c*(5 if j==i else -1)
 return {a:c for a,c in out.items() if c}
ereps=sorted({min(pmask(m,p) for p in ps) for m in masks})
blocks=[];prev={m:0 for m in ereps};ec=F(0);off=0;maxmetric=F(0)
auth=[line.split() for line in open('/tmp/p6pole/receipt.log') if line.startswith('chart_block ')]
for d in range(7):
 loc=weak(6,d);idx={n:i for i,n in enumerate(loc)}
 P=np.zeros((len(loc),len(loc)),dtype=np.int64)
 for j,n in enumerate(loc):
  for t,c in poly(n).items():
   assert abs(c)<2**53;P[idx[t],j]=c
 W=np.array([fact(n) for n in loc],dtype=np.int64);assert np.array_equal(P*W[:,None],P.T*W[None,:])
 # Idempotence and annihilation algebraically exact checked by polynomial substitution.
 assert np.array_equal(P@P,6**d*P)
 for j,n in enumerate(loc):
  out={}
  for t,c in poly(n).items():
   for h in range(6):
    if t[h]:
     u=list(t);u[h]-=1;u=tuple(u);out[u]=out.get(u,0)+c*t[h]
  assert all(v==0 for v in out.values())
 for m in ereps:
  stab=[p for p in ps if pmask(m,p)==m];seen=set();orbs=[]
  for n in loc:
   if n in seen:continue
   o=sorted({pstate(n,p) for p in stab});seen.update(o);orbs.append([idx[t] for t in o])
  nr=len(orbs)-prev[m];prev[m]=len(orbs);ri=np.array([L[m,loc[o[0]]] for o in orbs]);ns=np.array([S[i]*fact(loc[o[0]]) for i,o in zip(ri,orbs)])
  roots=np.sqrt(ns.astype(float))
  for k,v in zip(ns,roots):
   assert abs(F.from_float(v)**2-int(k))< F(int(k),2**48)
  # same QR chart convention to audit author's frozen lift (not new proposal)
  orep=[o[0] for o in orbs];Rall=np.column_stack([roots*np.sum(P[np.ix_(orep,o)],axis=1,dtype=np.int64)/6**d for o in orbs])
  _,_,piv=qr(Rall,pivoting=True,mode='economic');sel=piv[:nr];Rs=Rall[:,sel];G=Rs.T@Rs
  Bf=solve_triangular(cholesky(G,lower=True).T,np.eye(nr))
  ex=np.frexp(np.max(abs(Bf),axis=0))[1];z=np.rint(np.ldexp(Bf,28-ex[None,:])).astype(np.int64);B=np.ldexp(z.astype(float),ex[None,:]-28)
  rec=auth.pop(0);assert list(map(int,rec[1:5]))==[d,m,len(orbs),nr];assert sha(sel)==rec[5] and sha(z)==rec[6]
  E=Rs@B;ee=F(1,2**36)*fu(Rs)*fu(B);ec+=ee
  diff=E.T@E-np.eye(nr);err=2*F.from_float(float(np.max(np.sum(abs(diff),axis=1))))+F(1,2**34)*fu(E)**2+F(1,10**9)
  assert err<F(1,100);maxmetric=max(maxmetric,err)
  blocks.append((ri,off,E));off+=nr
assert not auth and off==801
Y=np.zeros((N,off))
for ii,j,x in blocks:Y[ii,j:j+x.shape[1]]=x
assert ec<F(1,1000) and (1+maxmetric)<F(1005,1000)**2 and F(1005,1000)+ec<F(101,100)
print('exact independent chart all 21 hashes, dim',off,'Eerror',float(ec),'max metric',float(maxmetric),flush=True)
# Independent one-mode Weyl sum; odd/even partial sums bracket exp(-9/8)
xx=F(9,8);term=F(1);s=term
for j in range(1,121):
 term*=-xx/j;s+=term
 if j==119:loexp=s
hiexp=s
assert loexp>0 and loexp<hiexp
scale=10**60
@lru_cache(None)
def coeff(n,k,d):
 if not d:return float(n==k)
 v=F(d,2)
 p=sum((-v)**(n-l)*v**(k-l)/F(f(n-l)*f(k-l)*f(l)) for l in range(min(n,k)+1))
 a=math.isqrt(f(n)*f(k)*scale*scale);rootlo=F(a,scale);roothi=F(a+1,scale)
 low,high=sorted([p*loexp*rootlo,p*hiexp*roothi]);x=float((low+high)/2)
 assert max(abs(F.from_float(x)-low),abs(F.from_float(x)-high))<F(1,2**49)
 assert abs(x)<=1+2**-49
 return x
@lru_cache(None)
def local(n,ds,r,exact):
 out=[]
 for d in ([r] if exact else range(r+1)):
  for t in weak(len(ds),d):
   v=math.prod(coeff(a,b,x) for a,b,x in zip(n,t,ds))
   if v:out.append((t,v))
 return out
@lru_cache(None)
def ratio(a,b):
 # exact rational sqrt proof (positive)
 x=math.sqrt(a/b);assert abs(F.from_float(x)**2-F(a,b))<F(1,2**46);assert x<=4
 return x
def bank(r,two):
 ll,rr,ss=(L,R,S) if r==6 else orbit(r,True);rows=[];cols=[];data=[];mass=0;maxn=0
 for col,(m,n) in enumerate(R):
  terms={}
  targets=list(v for u in adj[m] for v in adj[u]) if two else adj[m]
  nterm=0
  for v in targets:
   ds=[3*((v>>i&1)-(m>>i&1)) for i in range(6)];active=[i for i in range(6) if ds[i]]
   cap=r-sum(n[i] for i in range(6) if not ds[i])
   if cap<0:continue
   if not active:
    tt=[((),1.)] if (cap==0 or r==6) else []
   else:tt=local(tuple(n[i] for i in active),tuple(ds[i] for i in active),cap,r!=6)
   for t,w in tt:
    nn=list(n)
    for i,x in zip(active,t):nn[i]=x
    row=ll[v,tuple(nn)];terms[row]=terms.get(row,0)+(w if two else -w);nterm+=1
  maxn=max(maxn,nterm);mass+=nterm
  for row,w in terms.items():
   if w:rows.append(row);cols.append(col);data.append(w*ratio(int(S[col]),int(ss[row])))
 A=sparse.coo_matrix((data,(rows,cols)),shape=(len(rr),N)).tocsr();guard(A.data)
 # Conservative per-term/scatter L1 bound: ≤4 active factors each ≤1,
 # polynomial errors ≤2^-49; product γ4, summation γ_(maxn), orbit sqrt
 # squared error ≤2^-46 -> abs error ≤2^-44 since sqrt min>=1/sqrt12.
 assert maxn<16384
 e=F(mass,2**34)
 print('bank',r,two,len(rr),'uncompressed visits',mass,'nnz',A.nnz,'error',float(e),flush=True)
 local.cache_clear()
 return A,e
C,eC=bank(6,False);D,eD=bank(6,True);B7,e7=bank(7,False);B8,e8=bank(8,False);B9,e9=bank(9,False)
# Independent dense compressed bank products with norm propagated errors.
# Total exact A norm ≤ 7.65 +4 +16/4.65 <16, use 20.
d=[F(93,20)+i for i in range(4)];cs=[1/d[3]]+[1/d[i]-1/d[3] for i in range(3)]
assert all(0<c<1 for c in cs)
gamma=F(1,2**35)
def mul(A,B):
 if sparse.issparse(A):
  na=fu(A.data)
 else:na=fu(A)
 if sparse.issparse(B):nb=fu(B.data)
 else:nb=fu(B)
 out=A@B
 return out,gamma*na*nb
CY,pC=mul(C,Y);DY,pD=mul(D,Y);CCY,pCC=mul(C,CY)
G=[];ee=[]
for B in [B7,B8,B9]:
 BY,pB=mul(B,Y);BB,pBB=mul(B.T,BY)
 G.append(BB);ee.append(pBB+F(5)*pB)
# structural bank error exact operator-norm <= l1 entry error. C/B true norm <=4,D true norm<=16.
assert all(e<1 for e in [eC,eD,e7,e8,e9])
eA=eC+cs[0]*(eD+(8+eC)*eC)+sum(cs[i+1]*(8+e)*e for i,e in enumerate([e7,e8,e9]))+F(1,10**10)
# Numerically approximate chart center using approximate bank objects. 
diag=np.array([float(F(sum(n))+F(33,20)) for m,n in R])
assert all(abs(F.from_float(x)-F(sum(n))-F(33,20))<F(1,2**48) for x,(m,n) in zip(diag,R))
cf=[float(x) for x in cs];assert all(abs(F.from_float(x)-y)<F(1,2**50) for x,y in zip(cf,cs))
Z=diag[:,None]*Y+CY-cf[0]*(DY-CCY)-sum(cf[i+1]*g for i,g in enumerate(G))
# Bounds for dot products and seven scalar pointwise products/additions.
zerr=pC+cs[0]*(pD+pCC+F(5)*pC)+sum(cs[i+1]*e for i,e in enumerate(ee))+gamma*(F(8)*fu(Y)+fu(CY)+fu(DY)+fu(CCY)+sum(map(fu,G)))
A,pY=mul(Y.T,Z);err=F(41)*ec+F(10201,10000)*eA+F(101,100)*zerr+pY+gamma*fu(A)
A=(A+A.T)*.5;guard(A)
q=np.array(json.load(open('/tmp/p6pole/lift.json')),dtype=np.int64)
assert sha(q)=='b3d9c510516ab202e75356c40490d1d636b77531e4716f653d325a36b07a06eb'
assert np.max(abs(q))<=2**20
A+=np.ldexp((q[:,None]*q[None,:]).astype(float),-40)
# Real exact center entries <31, per-entry addition roundoff <=2^-47.
err+=F(off,2**47)
print('total_error',str(err),float(err),'chart',float(ec),'bank structural',float(eA),'arithmetic',float(zerr),flush=True)
# Different reserve and integer scale from author. Factor on .01 reserve, 2^-21 grid.
reserve=F(1,100);assert err<reserve
P=A.copy();P.flat[::off+1]-=float(reserve)
Z=np.rint(np.ldexp(cholesky(P,lower=True),21))
norms=[sum(int(x)**2 for x in row) for row in Z];assert max(norms)<2**53
Z2=Z@Z.T;assert np.array_equal(Z2,np.rint(Z2)) and np.array_equal(np.diag(Z2),norms)
prod=np.ldexp(Z2,-42);low=np.nextafter(A-prod,-np.inf);high=np.nextafter(A-prod,np.inf)
i=np.arange(off);low[i,i]=np.nextafter(low[i,i]-math.nextafter(float(reserve),math.inf),-np.inf);high[i,i]=np.nextafter(high[i,i]-math.nextafter(float(reserve),-math.inf),np.inf)
ticks=np.ceil(np.nextafter(np.maximum(abs(low),abs(high))*10**13,np.inf));assert np.max(ticks)*off<2**63 and np.max(ticks)<2**53
mr=int(np.max(np.sum(ticks.astype(np.int64),axis=1)))
margin=reserve-err-F(mr,10**13);assert margin>0
print('PASS',json.dumps(dict(max_res_ticks=mr,global_error=float(err),margin=float(margin),margin_exact=str(margin),factor=sha(Z),max_int_norm=max(norms),elapsed=time.monotonic()-start,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)),flush=True)
