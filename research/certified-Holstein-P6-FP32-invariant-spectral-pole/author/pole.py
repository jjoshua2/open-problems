import math,time,resource,json,hashlib,gc,base64,zlib
from array import array
from functools import lru_cache
import numpy as np
from scipy import sparse
from scipy.linalg import cholesky,solve_triangular,qr
from fractions import Fraction as F
from scipy.sparse.linalg import eigsh,LinearOperator
START=time.monotonic();M=6;E=-8.40;K=4;d7=7-6.75-K-E;d8=d7+1;d9=d7+2
def guard():
    if time.monotonic()-START>890 or resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>1500000:raise RuntimeError('resource cap')
def tuples(n,M):
    if not n:yield ()
    else:
        for j in range(M+1):
            for t in tuples(n-1,M-j):yield (j,)+t
def hom(n,d):
    if n==1:yield(d,)
    else:
        for i in range(d+1):
            for t in hom(n-1,d-i):yield(i,)+t
def transform(n,p):
    nn=[0]*6
    for i,j in enumerate(p):nn[j]=n[i]
    return tuple(nn)
f=math.factorial;fact=lambda n:math.prod(f(k) for k in n)
masks=[m for m in range(64) if m.bit_count()==3]
adj={}
for m in masks:
    adj[m]=[]
    for i in range(6):
        for dx in [-1,1]:
            j=(i+dx)%6
            if not (m>>i&1) or (m>>j&1):continue
            z=sum((m>>k)&1 for k in range(min(i,j)+1,max(i,j)))
            assert z%2==0
            adj[m].append(m^(1<<i)^(1<<j))
assert sum(map(len,adj.values()))==72
perms=[tuple((s+sgn*i)%6 for i in range(6)) for s in range(6) for sgn in [-1,1]]
pm={m:[sum(((m>>i)&1)<<p[i] for i in range(6)) for p in perms] for m in masks}
ereps=sorted(set(min(pm[m]) for m in masks))
stabs={m:[p for p,q in zip(perms,pm[m]) if q==m] for m in ereps}
def orbit_chart(nt):
    pn={n:[transform(n,p) for p in perms] for n in nt}
    look={};reps=[];sizes=[]
    for m in masks:
        for n in nt:
            if (m,n) in look:continue
            orb=set(zip(pm[m],pn[n]));i=len(reps);reps.append((m,n));sizes.append(len(orb))
            for x in orb:look[x]=i
    return look,reps,np.array(sizes)
lookup,reps,sizes=orbit_chart(list(tuples(6,M)));assert (len(lookup),len(reps))==(18480,1622)
N=len(reps);squ=np.sqrt(sizes);rank=np.array([sum(n) for m,n in reps]);print('local_census',N,len(lookup),flush=True)
def sha(a):return hashlib.sha256(np.asarray(a,dtype="<i8").tobytes(order="C")).hexdigest()
blocks=[];locprev=None;Pprev=None;offset=0;maxerr=0.; eE=F(0)
Sc=10**40
@lru_cache(None)
def sqrt_cert(n):
    l=math.isqrt(n*Sc*Sc);a=F(l,Sc);b=F(l+1,Sc);v=math.sqrt(n);w=F.from_float(v)
    assert max(abs(w-a),abs(w-b))<=a*F(1,2**50)
    return v
def safe(A):
    assert np.all(np.isfinite(A))
    amin=np.min(np.abs(A),where=(A!=0),initial=2.**200);amax=np.max(np.abs(A),initial=0.)
    assert amin>=2.**-200 and amax<=2.**200
def frob_upper(A):
    safe(A); ss=float(np.sum(A*A)); assert ss>=0 and np.isfinite(ss)
    u=F.from_float(ss)/(1-F(1,2**28));v=math.sqrt(float(u));
    while F.from_float(v)**2<u:v=math.nextafter(v,math.inf)
    return F.from_float(v)

locs=[list(hom(6,d)) for d in range(7)]
idxs=[{n:i for i,n in enumerate(t)} for t in locs]
Ds=[]; Ss=[]
for d in range(1,7):
 row=[];col=[];v=[]
 for j,n in enumerate(locs[d]):
  for i,x in enumerate(n):
   if x:
    a=list(n);a[i]-=1;row.append(idxs[d-1][tuple(a)]);col.append(j);v.append(x)
 D=sparse.csr_matrix((v,(row,col)),shape=(len(locs[d-1]),len(locs[d])),dtype=np.int64)
 S=sparse.csr_matrix((np.ones(len(v),dtype=np.int64),(col,row)),shape=D.shape[::-1])
 Ds.append(D);Ss.append(S)
def projection(d):
 N=len(locs[d]);Id=sparse.eye(N,dtype=np.int64,format='csr');A=Id.copy();B=Id.copy();P=6**d*Id
 for k in range(1,d+1):
  A=Ds[d-k]@A;B=B@Ss[d-k]
  term=B@A
  # maximum column sum <= d!/(d-k)!*8^k, multiply by 8^(d-k) bounded by 720*8^6.
  assert np.all(term.data%math.factorial(k)==0)
  term.data//=math.factorial(k);term.data*=(-1)**k*6**(d-k)
  P=P+term
 P.eliminate_zeros()
 if d:
  Z=Ds[d-1]@P;Z.eliminate_zeros();assert Z.nnz==0
 W=np.array([fact(n) for n in locs[d]],dtype=np.int64)
 H=P.multiply(W[:,None]).tocsr();assert (H-H.T).nnz==0
 # P_d^2=8^d P_d analytically via normal ordering; physical weighted self-adjointness exact tested.
 return P.toarray()


prevcount={m:0 for m in ereps}
for d in range(7):
    guard();loc=locs[d];idx=idxs[d];Pmat=projection(d)
    for m in ereps:
        stab=stabs[m];seen=set();orbits=[]
        for n in loc:
            if n in seen:continue
            orb=sorted(set(transform(n,p) for p in stab));seen.update(orb);orbits.append([idx[x] for x in orb])
        nr=len(orbits)-prevcount[m];prevcount[m]=len(orbits)
        ri=np.array([lookup[m,loc[o[0]]] for o in orbits]);assert len(set(ri))==len(ri)
        orep=np.array([o[0] for o in orbits])
        norm=np.array([sqrt_cert(int(sizes[i])*fact(loc[o[0]])) for i,o in zip(ri,orbits)])
        Rall=np.empty((len(orbits),len(orbits)),dtype=float)
        for j,o in enumerate(orbits):
            zz=np.sum(Pmat[np.ix_(orep,o)],axis=1,dtype=np.int64)
            assert np.max(abs(zz))<2**53
            Rall[:,j]=norm*zz/6**d
        if nr==0:
            blocks.append((ri,slice(offset,offset),np.empty((len(ri),0))))
            continue
        # Dimension exact by invariant uniform raising injection and quotient;
        # numerical QR chooses independent candidates only, later metric proves.
        _,_,piv=qr(Rall,pivoting=True,mode='economic')
        sel=piv[:nr];R=Rall[:,sel]
        G=R.T@R;L=cholesky(G,lower=True,check_finite=False)
        X=solve_triangular(L.T,np.eye(nr),lower=False,check_finite=False)
        ex=np.frexp(np.max(abs(X),axis=0))[1];z=np.rint(np.ldexp(X,28-ex[None,:])).astype(np.int64)
        B=np.ldexp(z.astype(float),ex[None,:]-28)
        assert np.max(abs(z))<=2**28 and np.array_equal(np.ldexp(B,28-ex[None,:]).astype(np.int64),z)
        safe(R);safe(B);EE=R@B;safe(EE)
        # R: exact integer times sqrt with relative error <=2^-50,
        # 2 scalar multiply/divides, then dense gamma <=2^-39.
        be=F(1,2**38)*frob_upper(R)*frob_upper(B)
        eE+=be
        metric=EE.T@EE;err2=float(np.max(np.sum(abs(metric-np.eye(nr)),axis=1)))
        # Exact Gram computed-product error <= gamma*||EE||F²;
        # max row-sum reduction inflated by 2 then absolute fixed reserve.
        bound=2*F.from_float(err2)+F(1,2**35)*frob_upper(EE)**2+F(1,10**9)
        assert bound<F(1,100)
        maxerr=max(maxerr,bound)
        print('chart_block',d,m,len(orbits),nr,sha(sel),sha(z),float(be),float(bound),flush=True)
        blocks.append((ri,slice(offset,offset+nr),EE));offset+=nr
assert offset==801 and sum(len(ri) for ri,sl,EE in blocks)==N
assert eE<F(1,1000) and (1+maxerr)<F(1005,1000)**2 and F(1005,1000)+eE<F(101,100)
assert F(101,100)**2*offset<90**2
print('chart_error_Frob_upper',str(eE),float(eE),flush=True)
print('chart_exact_census',offset,float(maxerr),'time',time.monotonic()-START,'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
del Pmat,Rall,G,R,B,X,L,z,EE;gc.collect();guard()
# Numerical sparse invariant assembly, no dense local operator; compact arrays and support-local cache.
ss=10**50;xx=F(9,8);s=F(1);term=s
for j in range(1,100):term*=-xx/j;s+=term
ee=(s,s-term*xx/100)
@lru_cache(None)
def one(n,k,v2):
    if v2==0:return float(n==k)
    assert abs(v2)==3
    den=2**(n+k)*f(n)*f(k)
    num=sum((-1)**(n-j)*math.comb(k,j)*(f(n)//f(n-j))*v2**(n+k-2*j)*2**(2*j) for j in range(min(n,k)+1))
    p=F(num,den)
    if p: assert abs(p)>=F(1,2**18*f(9)**2)
    l=math.isqrt(f(n)*f(k)*ss*ss);lo,hi=F(l,ss)*ee[0],F(l+1,ss)*ee[1]
    a,b=sorted([p*lo,p*hi]);c=float((a+b)/2)
    assert max(abs(F.from_float(c)-a),abs(F.from_float(c)-b))<=F(1,2**50)
    return c
@lru_cache(None)
def ratio(scol,srow):
    l=math.isqrt(scol*ss*ss//srow);v=math.sqrt(scol/srow)
    assert max(abs(F.from_float(v)-F(l,ss)),abs(F.from_float(v)-F(l+1,ss)))<=F(1,2**49)
    return v
assert ((1+F(1,2**50))**4/(1-F(8,2**53))-1)<F(1,2**46)
@lru_cache(maxsize=20000)
def small(n,vs,cap,exact):
    out=[]
    for k in tuples(len(vs),cap):
        if exact and sum(k)!=cap:continue
        val=1.
        for j in range(len(vs)):val*=one(n[j],k[j],vs[j])
        if val:out.append((k,val))
    return tuple(out)
def excite(n,vs,r,exact=False):
    sites=[i for i,v in enumerate(vs) if v]
    if not sites:
        if (sum(n)==r if exact else sum(n)<=r):yield n,1.
        return
    cap=r-sum(n[i] for i in range(6) if i not in sites)
    if cap<0:return
    for k,val in small(tuple(n[i] for i in sites),tuple(vs[i] for i in sites),cap,exact):
        b=list(n)
        for j,i in enumerate(sites):b[i]=k[j]
        yield tuple(b),val
def disp(m,n):return tuple(3*((n>>i&1)-(m>>i&1)) for i in range(6))
p2={}
for m in masks:
    dd={}
    for y in adj[m]:
        for n in adj[y]:dd[n]=dd.get(n,0)+1
    p2[m]=dd
def assembly(two=False,r=M):
    if r==M:look=lookup;rows=N;sq=squ;sz=sizes
    else:
        look,rr,sz=orbit_chart(list(hom(6,r)));rows=len(rr);sq=np.sqrt(sz);del rr
        assert (len(look),rows)=={7:(15840,1360),8:(25740,2200),9:(40040,3408)}[r]
    ir=array('i');vals=array('d');ptr=array('i',[0]);count=0;mass=0;tmax=0
    for j,(m,n) in enumerate(reps):
        if j%200==0:guard()
        co={};nterm=0;targets=p2[m] if two else {k:-1 for k in adj[m]}
        for k,mult in targets.items():
            for t,val in excite(n,disp(m,k),r,r!=M):
                i=look[k,t];co[i]=co.get(i,0.)+mult*val;count+=1;nterm+=1;mass+=abs(mult)
        tmax=max(tmax,nterm)
        for i in sorted(co):
            v=co[i]
            if v:ir.append(i);vals.append(v*ratio(int(sizes[j]),int(sz[i])))
        ptr.append(len(ir))
    A=sparse.csc_matrix((np.frombuffer(vals,dtype=np.float64),np.frombuffer(ir,dtype=np.int32),np.frombuffer(ptr,dtype=np.int32)),shape=(rows,N)).tocsr()
    assert tmax<16384
    em=F(mass)*(F(1,2**45)+F(1,2**38)*(1+F(1,2**45)))
    eop=4*em+(F(mass)+em)*(F(1,2**49)+F(1,2**50))
    print('sparse_operator_error_bound',two,r,mass,tmax,float(eop),flush=True)
    print('operator',two,r,rows,count,A.nnz,time.monotonic()-START,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    small.cache_clear();gc.collect();guard()
    safe(A.data);return A,eop
C,eC=assembly();D,eD=assembly(True);B7,eB7=assembly(False,7);B8,eB8=assembly(False,8)
print('rank9_preflight expanded40040 invariant3408, tile bytes',50260*64*8,'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1000000
B9,eB9=assembly(False,9)

def add(a,b):return(a[0]+b[0],a[1]+b[1])
def sub(a,b):return(a[0]-b[1],a[1]-b[0])
def qf(x):return(F(x),F(x))
def sqrt(x):
    a,b=x; l=math.isqrt(a.numerator*ss*ss//a.denominator); h=math.isqrt(b.numerator*ss*ss//b.denominator)+1
    return F(l,ss),F(h,ss)
KI=qf(4)
d7I=qf(F(93,20));d8I=add(d7I,qf(1));d9I=add(d7I,qf(2));d10I=add(d7I,qf(3))
def recip(a):return(1/a[1],1/a[0])
def scalar(a):
    z=float((a[0]+a[1])/2);assert max(abs(F.from_float(z)-a[0]),abs(F.from_float(z)-a[1]))<=F(1,2**49)
    return z
c10=scalar(recip(d10I));c7=scalar(sub(recip(d7I),recip(d10I)));c8=scalar(sub(recip(d8I),recip(d10I)));c9=scalar(sub(recip(d9I),recip(d10I)))
assert 0<c7<1 and 0<c8<1 and 0<c9<1 and 0<c10<1
diag=np.array([float(F(int(r))+F(33,20)) for r in rank])
assert all(abs(F.from_float(x)-(F(int(r))+F(33,20)))<=F(1,2**48) for x,r in zip(diag,rank))
eA=eC+eD+eC*(12+eC)+eB7*(12+eB7)+eB8*(12+eB8)+eB9*(12+eB9)+F(1,10**10)
structural=F(303,5)*eE+F(10201,10000)*eA
print('structural_bound',float(structural),'eA',float(eA),flush=True)
g=F(1,2**35)
assert F(2*50260+1,2**53-(2*50260+1))<g
assert F(2*16383+1,2**53-(2*16383+1))<F(1,2**38)
assert F(2*924+1,2**53-(2*924+1))<F(1,2**40)
def abnorm(A):
    B=abs(A);r=np.asarray(B.sum(axis=1)).ravel();c=np.asarray(B.sum(axis=0)).ravel()
    assert np.all(np.isfinite(r)) and np.all(np.isfinite(c))
    return 2*(math.ceil(max(float(np.max(r)),float(np.max(c))))+1)
nC,nD,nB7,nB8,nB9=map(abnorm,[C,D,B7,B8,B9])
YF=F(90);CN=6+eC;DN=36+eD;BN7=6+eB7;BN8=6+eB8;BN9=6+eB9
aC=g*nC*YF;aD=g*nD*YF
aCC=CN*aC+g*nC*(CN*YF+aC)
aB7=g*nB7*YF;aB8=g*nB8*YF;aB9=g*nB9*YF
aB72=BN7*aB7+g*nB7*(BN7*YF+aB7);aB82=BN8*aB8+g*nB8*(BN8*YF+aB8);aB92=BN9*aB9+g*nB9*(BN9*YF+aB9)
assert 9*YF+CN*YF+aC+DN*YF+aD+CN*CN*YF+aCC+BN7*BN7*YF+aB72+BN8*BN8*YF+aB82+BN9*BN9*YF+aB92<24000
eloc=aC+aD+aCC+aB72+aB82+aB92+g*24000
locnorm=(30+eA)*YF+eloc
rounding=F(101,100)*eloc+g*90*locnorm+g*10000
total=structural+rounding
print('rounding_bound',float(rounding),'total',float(total),'absnorms',[nC,nD,nB7,nB8,nB9],flush=True)
assert total<F(1,100)
tile=64
def blockcols(a,b):
    y=np.zeros((N,b-a))
    for ri,sl,EE in blocks:
        l=max(a,sl.start);h=min(b,sl.stop)
        if l<h:y[ri,l-a:h-a]=EE[:,l-sl.start:h-sl.start]
    return y
def pullmat(y):
    x=np.empty((offset,y.shape[1]),dtype=float)
    for ri,sl,EE in blocks:x[sl]=EE.T@y[ri]
    return x
def calc(a,b):
    y=blockcols(a,b);safe(y);cy=C@y;dy=D@y;ccy=C@cy;by7=B7@y;by8=B8@y;g7=B7.T@by7;g8=B8.T@by8;by9=B9@y;g9=B9.T@by9
    for arr in [cy,dy,ccy,by7,by8,by9,g7,g8,g9]:safe(arr)
    z=diag[:,None]*y+cy-c10*(dy-ccy)-c7*g7-c8*g8-c9*g9;safe(z)
    out=pullmat(z);safe(out);return out
t0=time.monotonic();first=calc(0,tile);t1=time.monotonic()-t0
estimate=t1*math.ceil(offset/tile)
print('preflight_tile',t1,estimate,'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'elapsed',time.monotonic()-START,flush=True)
assert time.monotonic()-START+estimate+120<890
center=np.empty((offset,offset),order='F',dtype=float);center[:,:tile]=first
for a in range(tile,offset,tile):
    guard();b=min(offset,a+tile);center[:,a:b]=calc(a,b)
    if a%(tile*16)==0:print('center_progress',a,time.monotonic()-START,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
for a in range(0,offset,tile):
    b=min(offset,a+tile)
    for c in range(a,offset,tile):
        d=min(offset,c+tile);m=(center[a:b,c:d]+center[c:d,a:b].T)*.5
        center[a:b,c:d]=m;center[c:d,a:b]=m.T
assert np.all(np.isfinite(center))
print('center_complete',time.monotonic()-START,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
del C,D,B7,B8,B9,blocks,first;small.cache_clear();gc.collect();guard()
# One fixed spectral proposal; frozen candidate lift, no retries.
val,vec=eigsh(center,k=2,which='SA',tol=1e-11,maxiter=1500,v0=np.random.default_rng(71229).normal(size=offset))
print('SCREEN',val.tolist(),[float(np.linalg.norm(center@vec[:,i]-val[i]*vec[:,i])) for i in range(2)],flush=True)
if val[1]<=.02:
    print('SCOPED SCREEN NONWIN',flush=True);raise SystemExit(0)
q=np.rint(vec[:,0]*2**20).astype(np.int64)
assert q.size==offset and 0<sum(int(v)**2 for v in q)<=2**42 and np.max(abs(q))<=2**20
open('lift.json','w').write(json.dumps(q.tolist()))
print('frozen lift digest',sha(q),flush=True)
for a in range(0,offset,tile):
    b=min(a+tile,offset);center[a:b]+=np.ldexp((q[a:b,None]*q[None,:]).astype(float),-40)
total+=F(offset,2**47)
r=F(1,50);P=center.copy(order='F');P.flat[::offset+1]-=float(r)
try:L=cholesky(P,lower=True,overwrite_a=True,check_finite=False)
except np.linalg.LinAlgError:
    print('SCOPED FACTOR NONWIN');raise SystemExit(0)
del P;gc.collect()
L=np.rint(np.ldexp(L,20));norms=[sum(int(x)**2 for x in row) for row in L]
assert max(norms)<2**53
print('factor',sha(L),max(norms),flush=True)
# Save exact integer factor for peer.
np.save('factor.npy',L.astype('<i8'))
mx=0
for a in range(0,offset,tile):
    b=min(a+tile,offset);prod=L[a:b]@L.T
    assert np.array_equal(prod,np.rint(prod)) and all(prod[k-a,k]==norms[k] for k in range(a,b))
    prod=np.ldexp(prod,-40)
    mat=center[a:b]-prod
    lo=np.nextafter(mat,-np.inf);hi=np.nextafter(mat,np.inf)
    for k in range(a,b):
        lo[k-a,k]=np.nextafter(lo[k-a,k]-math.nextafter(float(r),math.inf),-np.inf)
        hi[k-a,k]=np.nextafter(hi[k-a,k]-math.nextafter(float(r),-math.inf),np.inf)
    ticks=np.ceil(np.nextafter(np.maximum(abs(lo),abs(hi))*1e12,math.inf)).astype('int64')
    assert np.max(ticks)<2**53 and np.max(ticks)*offset<2**63
    mx=max(mx,int(np.max(ticks.sum(axis=1))));guard()
margin=r-total-F(mx,10**12)
print('PSD_RESULT',str(total),str(mx),str(margin),float(margin),time.monotonic()-START,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
if margin<=0:print('SCOPED RESIDUAL NONWIN');raise SystemExit(0)
print('PASS',flush=True)
