import os, time, resource, itertools, math, json, sys
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh,LinearOperator
from functools import lru_cache
START=time.monotonic()
M=5; E=-11.75; Eold=-11.9655620344
K=math.sqrt(16+8*math.sqrt(2))
d=M+1-9-K-E; dold=M+1-9-K-Eold
previous=np.array([[2.6239457750138886,0.1469868206900376,-0.14905701283899597,-0.15809883684279652,-0.006003428836141125,-0.006367597860609377,-0.006003428836141125,-0.006367597860609377,0,0,-1.1e-39,-2.3246135431507745e-39,0,0,0,0],[0.1469868206900376,3.502687745884676,-0.15809883684279652,-0.24221764586336847,-0.006367597860609377,-0.01408621575620118,-0.006367597860609377,-0.01408621575620118,0,0,-2.3246135431507745e-39,-4.93125e-39,0,0,0,0],[-0.14905701283899597,-0.15809883684279652,2.2763260867916357,0.28760604816851476,-0.14905701283899597,-0.15809883684279652,-0.14905701283899597,-0.15809883684279652,-0.006003428836141125,-0.006367597860609377,-0.14905701283899597,-0.15809883684279652,0,0,0,0],[-0.15809883684279652,-0.24221764586336847,0.28760604816851476,3.0257272416131515,-0.15809883684279652,-0.24221764586336847,-0.15809883684279652,-0.24221764586336847,-0.006367597860609377,-0.01408621575620118,-0.15809883684279652,-0.24221764586336847,0,0,0,0],[-0.006003428836141125,-0.006367597860609377,-0.14905701283899597,-0.15809883684279652,2.2823295156277768,0.2939736413800752,-2.2e-39,-4.649227086301549e-39,-0.14905701283899597,-0.15809883684279652,-0.006003428836141125,-0.006367597860609377,-0.008490130480812503,-0.009005143254211687,-2.2e-39,-4.649227086301549e-39],[-0.006367597860609377,-0.01408621575620118,-0.15809883684279652,-0.24221764586336847,0.2939736413800752,3.0398134573693527,-4.649227086301549e-39,-9.8625e-39,-0.15809883684279652,-0.24221764586336847,-0.006367597860609377,-0.01408621575620118,-0.009005143254211687,-0.01992091736493329,-4.649227086301549e-39,-9.8625e-39],[-0.006003428836141125,-0.006367597860609377,-0.14905701283899597,-0.15809883684279652,-2.2e-39,-4.649227086301549e-39,2.2823295156277768,0.2939736413800752,-0.14905701283899597,-0.15809883684279652,-0.006003428836141125,-0.006367597860609377,-0.008490130480812503,-0.009005143254211687,-2.2e-39,-4.649227086301549e-39],[-0.006367597860609377,-0.01408621575620118,-0.15809883684279652,-0.24221764586336847,-4.649227086301549e-39,-9.8625e-39,0.2939736413800752,3.0398134573693527,-0.15809883684279652,-0.24221764586336847,-0.006367597860609377,-0.01408621575620118,-0.009005143254211687,-0.01992091736493329,-4.649227086301549e-39,-9.8625e-39],[0,0,-0.006003428836141125,-0.006367597860609377,-0.14905701283899597,-0.15809883684279652,-0.14905701283899597,-0.15809883684279652,1.9347098274055237,0.4345928688585525,-0.29811402567799195,-0.31619767368559304,-0.21079844912372867,-0.223585519258494,-0.29811402567799195,-0.31619767368559304],[0,0,-0.006367597860609377,-0.01408621575620118,-0.15809883684279652,-0.24221764586336847,-0.15809883684279652,-0.24221764586336847,0.4345928688585525,2.5628529530978277,-0.31619767368559304,-0.48443529172673694,-0.223585519258494,-0.3425474798260591,-0.31619767368559304,-0.48443529172673694],[-1.1e-39,-2.3246135431507745e-39,-0.14905701283899597,-0.15809883684279652,-0.006003428836141125,-0.006367597860609377,-0.006003428836141125,-0.006367597860609377,-0.29811402567799195,-0.31619767368559304,1.9407132562416647,0.44096046207011286,-3.111269837220809e-39,-6.574999999999999e-39,-4.4e-39,-9.298454172603098e-39],[-2.3246135431507745e-39,-4.93125e-39,-0.15809883684279652,-0.24221764586336847,-0.006367597860609377,-0.01408621575620118,-0.006367597860609377,-0.01408621575620118,-0.31619767368559304,-0.48443529172673694,0.44096046207011286,2.576939168854029,-6.574999999999999e-39,-1.3947681258904648e-38,-9.298454172603098e-39,-1.9725e-38],[0,0,0,0,-0.008490130480812503,-0.009005143254211687,-0.008490130480812503,-0.009005143254211687,-0.21079844912372867,-0.223585519258494,-3.111269837220809e-39,-6.574999999999999e-39,2.2823295156277768,0.2939736413800752,-3.111269837220809e-39,-6.574999999999999e-39],[0,0,0,0,-0.009005143254211687,-0.01992091736493329,-0.009005143254211687,-0.01992091736493329,-0.223585519258494,-0.3425474798260591,-6.574999999999999e-39,-1.3947681258904648e-38,0.2939736413800752,3.0398134573693527,-6.574999999999999e-39,-1.3947681258904648e-38],[0,0,0,0,-2.2e-39,-4.649227086301549e-39,-2.2e-39,-4.649227086301549e-39,-0.29811402567799195,-0.31619767368559304,-4.4e-39,-9.298454172603098e-39,-3.111269837220809e-39,-6.574999999999999e-39,1.599096996855553,0.5879472827601504],[0,0,0,0,-4.649227086301549e-39,-9.8625e-39,-4.649227086301549e-39,-9.8625e-39,-0.31619767368559304,-0.48443529172673694,-9.298454172603098e-39,-1.9725e-38,-6.574999999999999e-39,-1.3947681258904648e-38,0.5879472827601504,2.1140648803387054]])
def check():
    if time.monotonic()-START>650 or resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>1800000: raise RuntimeError("budget")
masks=[m for m in range(256) if m.bit_count()==4]
adj={}
for m in masks:
    adj[m]=[]
    for i in range(8):
        for dx in [-1,1]:
            j=(i+dx)%8
            if not (m>>i&1) or (m>>j&1): continue
            z=sum((m>>k)&1 for k in range(min(i,j)+1,max(i,j)))
            assert (z+(abs(i-j)==7))%2==0
            adj[m].append(m^(1<<i)^(1<<j))
assert sum(map(len,adj.values()))==320 and sum(len(v)**2 for v in adj.values())==1600
for rank in [2,3]:
    ds=rank+1-9-K-Eold
    val=-9-Eold-8*(1-math.exp(-4.5)*sum(4.5**k/math.factorial(k) for k in range(rank+1)))/ds
    print("old_control",rank,val,flush=True)
    assert val<(-5.977042880837 if rank==2 else -.059560686111)
def tuples(n,M):
    if not n:
        yield ()
    else:
        for j in range(M+1):
            for t in tuples(n-1,M-j): yield (j,)+t
nt=list(tuples(8,M)); assert len(nt)==1287
perm=[tuple((s+sgn*i)%8 for i in range(8)) for s in range(8) for sgn in [-1,1]]
pm={m:[sum(((m>>i)&1)<<p[i] for i in range(8)) for p in perm] for m in masks}
def transform(n,p):
    nn=[0]*8
    for i,j in enumerate(p): nn[j]=n[i]
    return tuple(nn)
pn={n:[transform(n,p) for p in perm] for n in nt}
lookup={};reps=[];sizes=[]
for m in masks:
    for n in nt:
        if (m,n) in lookup: continue
        orb=set(zip(pm[m],pn[n])); i=len(reps); reps.append((m,n));sizes.append(len(orb))
        for x in orb: lookup[x]=i
assert len(lookup)==90090 and len(reps)==5763
N=len(reps); sizes=np.array(sizes); squ=np.sqrt(sizes); rank=np.array([sum(n) for m,n in reps])
print("census",N,len(lookup),time.monotonic()-START,flush=True)
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from scipy.linalg import cholesky
import hashlib,gc
f=math.factorial
L=122880; L6=245760; L7=491520
# exact total-rank boundary orbit charts
def chart(r):
    ntj=[n for n in tuples(8,r) if sum(n)==r]
    pnj={n:[transform(n,p) for p in perm] for n in ntj}
    look={};repsj=[];sizesj=[]
    for m in masks:
        for n in ntj:
            if (m,n) in look:continue
            orb=set(zip(pm[m],pnj[n]));i=len(repsj);repsj.append((m,n));sizesj.append(len(orb))
            for x in orb:look[x]=i
    assert (len(look),len(repsj))=={6:(120120,7620),7:(240240,15120)}[r]
    return repsj,sizesj
reps6,sizes6=chart(6);reps7,sizes7=chart(7)
def metric(R,sizes,scale):
    assert all(scale%math.prod(f(k) for k in n)==0 for m,n in R)
    return np.array([int(s)*scale//math.prod(f(k) for k in n) for s,(m,n) in zip(sizes,R)],dtype=np.int64)
G=metric(reps,sizes,120); G6=metric(reps6,sizes6,720);G7=metric(reps7,sizes7,5040)
@lru_cache(None)
def one(n,k,v2):
    v=F(v2,2)
    if v2==0:return F(int(n==k))
    return sum(F((-1)**(n-j)*math.comb(n,j),f(k-j))*v**(n+k-2*j) for j in range(min(n,k)+1))
@lru_cache(None)
def expand(n,vs,scale):
    sites=[i for i,v in enumerate(vs) if v]
    if not sites:return ((n,scale),) if sum(n)<=5 else ()
    cap=5-sum(n[i] for i in range(8) if i not in sites)
    out=[]
    for k in tuples(len(sites),cap):
        b=list(n);val=F(1)
        for j,i in enumerate(sites):val*=one(n[i],k[j],vs[i]);b[i]=k[j]
        if val:
            vv=val*scale
            assert vv.denominator==1,(n,vs,k,vv)
            out.append((tuple(b),vv.numerator))
    return tuple(out)
def disp(m,n):return tuple(3*((n>>i&1)-(m>>i&1)) for i in range(8))
p2={}
for m in masks:
    dd=defaultdict(int)
    for y in adj[m]:
        for n in adj[y]:dd[n]+=1
    p2[m]=dd
def sha_sparse(A):
    h=hashlib.sha256()
    for a in [A.indptr,A.indices,A.data]:h.update(np.asarray(a,dtype='<i8').tobytes())
    return h.hexdigest()
def bank(two=False,rankboundary=0):
    R={0:reps,6:reps6,7:reps7}[rankboundary]
    scale={0:L,6:L6,7:L7}[rankboundary]
    nb=3 if two else 1
    rr=[[] for _ in range(nb)];cc=[[] for _ in range(nb)];vv=[[] for _ in range(nb)]
    count=0
    for i,(m,n) in enumerate(R):
        if i%100==0:check()
        co=[defaultdict(int) for _ in range(nb)]
        targets=p2[m] if two else {k:-1 for k in adj[m]}
        for k,mult in targets.items():
            j=(m^k).bit_count()//2 if two else 0
            for t,v in expand(n,disp(m,k),scale):
                co[j][lookup[k,t]]+=mult*v;count+=1
        for j in range(nb):
            for col,val in co[j].items():
                if val:
                    assert abs(val)<2**63
                    rr[j].append(i);cc[j].append(col);vv[j].append(val)
    out=[sparse.csr_matrix((vv[j],(rr[j],cc[j])),shape=(len(R),N),dtype=np.int64) for j in range(nb)]
    print("exact_bank",two,rankboundary,count,[a.nnz for a in out],[sha_sparse(a) for a in out],resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    expand.cache_clear();return out
C,=bank(); D=bank(True); B6,=bank(False,6); B7,=bank(False,7)
def weighted(A,g):
    k=max(abs(A.data),default=0)
    assert int(k)*int(max(g))<2**63
    return A.multiply(g[:,None]).tocsr()
CF=weighted(C,G); DF=[weighted(a,G) for a in D]
for A in [CF]+DF:assert (A-A.T).nnz==0
def gram(A,g):
    norms=[0]*N
    for i in range(A.shape[0]):
        for p in range(A.indptr[i],A.indptr[i+1]):
            k=int(A.indices[p]);x=int(A.data[p]);norms[k]+=int(g[i])*x*x
    bound=max(norms);assert bound<2**63,("int64 gram bound",bound)
    P=(A.T@weighted(A,g)).tocsr();assert np.array_equal(P.diagonal(),np.asarray(norms,dtype=np.int64));assert (P-P.T).nnz==0
    print("exact_gram",P.nnz,str(bound),sha_sparse(P),flush=True)
    return P
C2=gram(C,G);B62=gram(B6,G6);B72=gram(B7,G7)
del C,D,B6,B7;gc.collect();check()
# exact directed scalar bounds
x=F(9,4);s=F(1);term=s
for j in range(1,101):term*=x/j;s+=term
tail=term*x/101/(1-x/102)
e=(1/(s+tail),1/s)
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def neg(a):return(-a[1],-a[0])
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    xx=[i*j for i in a for j in b];return(min(xx),max(xx))
def qf(x):return(F(x),F(x))
def div(a,b):
    assert b[0]>0
    return mul(a,(1/b[1],1/b[0]))
e2=mul(e,e)
S=10**40
def sqrt(x):
    a,b=x
    l=math.isqrt(a.numerator*S*S//a.denominator);h=math.isqrt(b.numerator*S*S//b.denominator)+1
    assert F(l,S)**2<=a and F(h,S)**2>=b
    return F(l,S),F(h,S)
Kint=sqrt(add(qf(16),mul(qf(8),sqrt(qf(2)))))
d6=sub(qf(F(35,4)),Kint);d7=add(d6,qf(1));d8=add(d6,qf(2))
assert d6[0]>0
print("K/d6",list(map(str,Kint)),list(map(str,d6)),flush=True)
def fl(x):
    y=float(x)
    if F.from_float(y)>x:y=np.nextafter(y,-np.inf)
    assert F.from_float(float(y))<=x
    return y
def ce(x):
    y=float(x)
    if F.from_float(y)<x:y=np.nextafter(y,np.inf)
    assert F.from_float(float(y))>=x
    return y
# row-chunk dense outward enclosure, avoid full temporaries
chunk=128
lo=np.zeros((N,N));hi=np.zeros((N,N))
for i in range(N):
    a=F(int(G[i]))*(int(rank[i])-9+F(47,4));lo[i,i]=fl(a);hi[i,i]=ce(a)
def add_bank(A,coeff):
    l,h=fl(coeff[0]),ce(coeff[1])
    assert l<=h
    for i in range(0,N,chunk):
        j=min(N,i+chunk); bi=A[i:j].toarray()
        # exact integer to double interval; verify backcast, outward only on rounded side
        assert max(abs(bi).ravel(),default=0)<2**63-2048
        b=bi.astype(np.float64);back=b.astype(np.int64)
        bl=np.where(back>bi,np.nextafter(b,-np.inf),b)
        bh=np.where(back<bi,np.nextafter(b,np.inf),b)
        assert np.all(bl.astype(np.int64)<=bi) and np.all(bh.astype(np.int64)>=bi)
        # scalar coefficient sign or sign-crossing handled by all endpoints
        w0=bl*l;w1=bl*h;w2=bh*l;w3=bh*h
        v=np.nextafter(np.minimum(np.minimum(w0,w1),np.minimum(w2,w3)),-np.inf)
        w=np.nextafter(np.maximum(np.maximum(w0,w1),np.maximum(w2,w3)),np.inf)
        lo[i:j]=np.nextafter(lo[i:j]+v,-np.inf);hi[i:j]=np.nextafter(hi[i:j]+w,np.inf)
        if i%(chunk*8)==0:check()
    gc.collect();check()
add_bank(CF,div(e,qf(L)))
for a,v in zip(DF,[qf(1),e,e2]):add_bank(a,neg(div(v,mul(qf(L),d8))))
add_bank(C2,div(e2,mul(qf(L*L),d8)))
# G6 metric=6 times normalizing retained 120, G7 metric=42 times retained
add_bank(B62,neg(div(mul(qf(2),e2),mul(qf(6*L6*L6),mul(d6,d8)))))
add_bank(B72,neg(div(e2,mul(qf(42*L7*L7),mul(d7,d8)))))
del CF,DF,C2,B62,B72;gc.collect()
# intervals of symmetric exact form; use intersection, update once per block with transpose (safe monotone shrink)
maxwidth=0.
for i in range(0,N,chunk):
    j=min(N,i+chunk)
    lo[i:j]=np.maximum(lo[i:j],lo[:,i:j].T);hi[i:j]=np.minimum(hi[i:j],hi[:,i:j].T)
    assert np.all(lo[i:j]<=hi[i:j]) and np.all(np.isfinite(lo[i:j])) and np.all(np.isfinite(hi[i:j]))
    maxwidth=max(maxwidth,float(np.max(hi[i:j]-lo[i:j])))
print("enclosure",maxwidth,time.monotonic()-START,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
check()
# construct proposal center in Fortran layout to allow in-place SciPy cholesky
center=np.empty((N,N),order='F',dtype=np.float64)
for i in range(0,N,chunk):
    j=min(N,i+chunk);center[i:j]=(lo[i:j]+hi[i:j])*.5
center.flat[::N+1]-=G.astype(float)*.05
Zf=cholesky(center,lower=True,overwrite_a=True,check_finite=False);del center;gc.collect();check()
Q=2**19
np.multiply(Zf,Q,out=Zf);np.rint(Zf,out=Zf)
assert np.all(np.isfinite(Zf)) and np.max(abs(Zf))<2**53
norms=[];hf=hashlib.sha256();maxz=0
for i in range(0,N,chunk):
    j=min(N,i+chunk);zz=Zf[i:j].astype('<i8')
    assert np.array_equal(zz.astype(float),Zf[i:j])
    hf.update(zz.tobytes());maxz=max(maxz,int(np.max(abs(zz))))
    for row in zz:norms.append(sum(int(z)*int(z) for z in row))
    check()
maxnorm=max(norms);assert maxnorm<2**53,("factor integer dot",maxnorm)
h=hf.hexdigest()
print("factor",h,maxz,str(maxnorm),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
# exact integer dot row blocks; directed residual against reserve G/20; avoid full product.
err=np.empty(N,dtype=np.int64);maxcell=0
for i in range(0,N,chunk):
    j=min(N,i+chunk)
    prod=Zf[i:j]@Zf.T
    assert np.all(np.isfinite(prod)) and np.array_equal(prod,np.rint(prod))
    assert all(prod[k-i,k]==norms[k] for k in range(i,j))
    prod/=Q*Q
    a=np.nextafter(lo[i:j]-prod,-np.inf);b=np.nextafter(hi[i:j]-prod,np.inf)
    for k in range(i,j):
        r=F(int(G[k]),20)
        a[k-i,k]=np.nextafter(a[k-i,k]-ce(r),-np.inf)
        b[k-i,k]=np.nextafter(b[k-i,k]-fl(r),np.inf)
    ra=np.maximum(abs(a),abs(b))
    rceil=np.ceil(np.nextafter(ra*1e9,np.inf))
    mc=float(np.max(rceil));maxcell=max(maxcell,mc);assert mc*N<2**63
    err[i:j]=np.sum(rceil.astype(np.int64),axis=1,dtype=np.int64)
    check()
assert all(20*int(v)<int(g)*10**9 for v,g in zip(err,G))
minmargin=min(int(g)*10**9-20*int(v) for v,g in zip(err,G))
idx=int(np.argmax(err/G))
print("EXACT_PSD",json.dumps(dict(Q=Q,factor_sha256=h,max_factor=str(maxz),max_norm=str(maxnorm),maxcell=str(maxcell),maxres_ticks=str(int(max(err))),worst_ratio_index=idx,worst_ratio_ticks=str(int(err[idx])),worst_ratio_G=str(int(G[idx])),minmargin=str(minmargin),seconds=time.monotonic()-START,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,rows=N,rank6rows=len(reps6),rank7rows=len(reps7))),flush=True)
