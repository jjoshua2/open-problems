import time,resource,math,json,sys,itertools,os,gc,hashlib
import numpy as np
from scipy import sparse
from scipy.linalg import cholesky
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
START=time.monotonic()
def check():
    assert time.monotonic()-START<585 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1900000
def tuples(n,M):
    if n==0:
        yield ()
    else:
        for j in range(M+1):
            for t in tuples(n-1,M-j):yield (j,)+t
masks=[m for m in range(256) if m.bit_count()==4]
adj={}
seam=0
for m in masks:
    adj[m]=[]
    occ=[j for j in range(8) if m>>j&1]
    for i,a in enumerate(occ):
        for delta in [-1,1]:
            b=(a+delta)%8
            if b in occ:continue
            rem=[j for j in occ if j!=a]
            j=sum(x<b for x in rem);wrap=abs(a-b)==7
            assert (i+j+wrap)%2==0
            seam+=wrap
            adj[m].append(m^(1<<a)^(1<<b))
assert seam==40 and sum(map(len,adj.values()))==320
def rotate(m,n):
    return ((m<<1)&255)|(m>>7),n[-1:]+n[:-1]
def reflect(m,n):
    return sum(((m>>i)&1)<<((-i)%8) for i in range(8)),n[:1]+n[:0:-1]
def chart(r,exact,fac):
    ts=[n for n in tuples(8,r) if not exact or sum(n)==r]
    look={};reps=[];sizes=[]
    for m in masks:
        for n in ts:
            q=(m,n)
            if q in look:continue
            # generate via two generators, no direct permutation table
            orb={q};todo=[q]
            for a,b in todo:
                for v in [rotate(a,b),reflect(a,b)]:
                    if v not in orb:orb.add(v);todo.append(v)
            i=len(reps);reps.append(q);sizes.append(len(orb))
            for v in orb:look[v]=i
    metric=np.array([s*fac//math.prod(math.factorial(k) for k in n) for s,(m,n) in zip(sizes,reps)],dtype=np.int64)
    assert all(s*fac%math.prod(math.factorial(k) for k in n)==0 for s,(m,n) in zip(sizes,reps))
    return reps,sizes,look,metric
reps,sizes,lookup,G=chart(5,False,120)
reps6,sizes6,look6,G6=chart(6,True,720)
reps7,sizes7,look7,G7=chart(7,True,5040)
N=len(reps);rank=np.array([sum(n) for m,n in reps])
assert (N,len(reps6),len(reps7),len(lookup),len(look6),len(look7))==(5763,7620,15120,90090,120120,240240)
print("census",N,len(reps6),len(reps7),flush=True)
L,L6,L7=122880,245760,491520
f=math.factorial
@lru_cache(None)
def poly(out,src,v):
    # Direct Bargmann expansion coefficient m!/j! ... with common source factorial.
    if not v:return (int(out==src),1)
    den=2**(out+src)*f(src)
    num=sum((-1)**(src-j)*math.comb(out,j)*(f(src)//f(src-j))*v**(out+src-2*j)*2**(2*j) for j in range(min(out,src)+1))
    return num,den
@lru_cache(maxsize=100000)
def expand(src,vs,R,exact,scale):
    non=[i for i in range(8) if vs[i]]
    cap=R-sum(src[i] for i in range(8) if not vs[i])
    if cap<0:return ()
    out=[]
    for ks in tuples(len(non),cap):
        if exact and sum(ks)!=cap:continue
        dest=list(src);a=scale;b=1
        for i,k in zip(non,ks):
            dest[i]=k;x,y=poly(k,src[i],vs[i]);a*=x;b*=y
        if a:
            assert a%b==0
            out.append((tuple(dest),a//b))
    return tuple(out)
def disp(a,b):return tuple(3*((b>>i&1)-(a>>i&1)) for i in range(8))
p2={}
for m in masks:
    d=defaultdict(int)
    for y in adj[m]:
        for n in adj[y]:d[n]+=1
    p2[m]=d
def sha_sparse(A):
    h=hashlib.sha256()
    for a in [A.indptr,A.indices,A.data]:h.update(np.asarray(a,dtype='<i8').tobytes())
    return h.hexdigest()
def bank(two=False,R=5):
    dest,siz,lk,scale={5:(reps,sizes,lookup,L),6:(reps6,sizes6,look6,L6),7:(reps7,sizes7,look7,L7)}[R]
    nb=3 if two else 1
    rr=[[] for _ in range(nb)];cc=[[] for _ in range(nb)];vv=[[] for _ in range(nb)]
    count=0
    for col,(m,n) in enumerate(reps):
        if col%100==0:check()
        co=[defaultdict(int) for _ in range(nb)]
        targets=p2[m] if two else {x:-1 for x in adj[m]}
        for k,mult in targets.items():
            j=(m^k).bit_count()//2 if two else 0
            for t,v in expand(n,disp(m,k),R,R>5,scale):
                co[j][lk[k,t]]+=mult*v*sizes[col];count+=1
        for j in range(nb):
            for row,val in co[j].items():
                if val:
                    assert val%siz[row]==0 and abs(val//siz[row])<2**63
                    rr[j].append(row);cc[j].append(col);vv[j].append(val//siz[row])
    out=[sparse.csr_matrix((vv[j],(rr[j],cc[j])),shape=(len(dest),N),dtype=np.int64) for j in range(nb)]
    print("exact_bank_forward",two,R,count,[a.nnz for a in out],[sha_sparse(a) for a in out],resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    expand.cache_clear();return out
C,=bank();D=bank(True);B6,=bank(False,6);B7,=bank(False,7)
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
for j in range(1,100):term*=-x/j;s+=term
# odd lower; next (even) partial is upper
e=(s,s-term*x/100)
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
S=10**50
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
