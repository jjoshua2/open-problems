import os, time, resource, itertools, math, json, sys
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh,LinearOperator
from functools import lru_cache
START=time.monotonic()
M=5; E=-11.60; Eold=-11.9655620344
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
f=math.factorial
@lru_cache(None)
def one(n,k,v2):
    v=v2/2
    if v2==0: return float(n==k)
    return math.exp(-v*v/2)*math.sqrt(f(n)*f(k))*sum((-1)**(n-j)*v**(n+k-2*j)/(f(n-j)*f(k-j)*f(j)) for j in range(min(n,k)+1))
@lru_cache(None)
def excite(n,vs):
    sites=[i for i,v in enumerate(vs) if v]
    if not sites: return ((n,1.),)
    cap=M-sum(n[i] for i in range(8) if i not in sites)
    out=[]
    for k in tuples(len(sites),cap):
        b=list(n); val=1.
        for j,i in enumerate(sites):
            val*=one(n[i],k[j],vs[i]); b[i]=k[j]
        if val: out.append((tuple(b),val))
    return tuple(out)
def disp(m,n): return tuple(3*((n>>i&1)-(m>>i&1)) for i in range(8))
paths=[{} for _ in masks]
p2={}
for m in masks:
    dd={}
    for y in adj[m]:
        for n in adj[y]: dd[n]=dd.get(n,0)+1
    p2[m]=dd
def assembly(two):
    rr=[];cc=[];vv=[];count=0
    for j,(m,n) in enumerate(reps):
        if j%100==0: check()
        targets=p2[m] if two else {k:-1 for k in adj[m]}
        co={}
        for k,mult in targets.items():
            for t,v in excite(n,disp(m,k)):
                i=lookup[k,t];co[i]=co.get(i,0.)+mult*v
                count+=1
        for i,v in co.items():
            if v: rr.append(i);cc.append(j);vv.append(v*squ[j]/squ[i])
    A=sparse.coo_matrix((vv,(rr,cc)),shape=(N,N)).tocsr()
    diff=A-A.T;err=max(abs(diff.data),default=0)
    assert err<1e-10
    print("assembly",two,count,A.nnz,err,time.monotonic()-START,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    return (A+A.T)*.5
C=assembly(False);D=assembly(True)

def boundary(r):
    ntj=[n for n in tuples(8,r) if sum(n)==r]
    pnj={n:[transform(n,p) for p in perm] for n in ntj}
    look={};repsj=[];sizesj=[]
    for m in masks:
        for n in ntj:
            if (m,n) in look:continue
            orb=set(zip(pm[m],pnj[n]));i=len(repsj);repsj.append((m,n));sizesj.append(len(orb))
            for x in orb:look[x]=i
    assert (len(look),len(repsj))=={6:(120120,7620),7:(240240,15120),8:(450450,28377)}[r]
    sq=np.sqrt(sizesj)
    @lru_cache(None)
    def excitej(n,vs):
        sites=[i for i,v in enumerate(vs) if v]
        cap=r-sum(n[i] for i in range(8) if i not in sites)
        out=[]
        for k in tuples(len(sites),cap):
            if sum(k)!=cap:continue
            b=list(n);val=1.
            for j,i in enumerate(sites):
                val*=one(n[i],k[j],vs[i]);b[i]=k[j]
            if val:out.append((tuple(b),val))
        return tuple(out)
    rr=[];cc=[];vv=[];cnt=0
    for j,(m,n) in enumerate(reps):
        if j%100==0:check()
        co={}
        for k in adj[m]:
            for t,v in excitej(n,disp(m,k)):
                i=look[k,t];co[i]=co.get(i,0.)-v;cnt+=1
        for i,v in co.items():
            if v:rr.append(i);cc.append(j);vv.append(v*squ[j]/sq[i])
    B=sparse.coo_matrix((vv,(rr,cc)),shape=(len(repsj),N)).tocsr()
    G=B.T@B
    err=max(abs((G-G.T).data),default=0.)
    print("boundary",r,len(repsj),cnt,B.nnz,G.nnz,err,time.monotonic()-START,flush=True);assert err<1e-10
    return G
import gc
G6=boundary(6);gc.collect()
G7=boundary(7);gc.collect()
G8=boundary(8);gc.collect()
d7=d+1;d8=d+2;d9=d+3
oldE=-11.75; oldd=M+1-9-K-oldE
def rank67_old(x):return (rank-9-oldE)*x+C@x-(D@x-C@(C@x))/(oldd+2)-(1/oldd-1/(oldd+2))*(G6@x)-(1/(oldd+1)-1/(oldd+2))*(G7@x)
def rank67_new(x):return (rank-9-E)*x+C@x-(D@x-C@(C@x))/d8-(1/d-1/d8)*(G6@x)-(1/d7-1/d8)*(G7@x)
for name,fn in [('rank67_old',rank67_old),('rank67_new',rank67_new)]:
    op=LinearOperator((N,N),matvec=fn,dtype=float)
    val,vec=eigsh(op,k=1,which='SA',tol=1e-11,maxiter=2000,v0=np.random.default_rng(71229).normal(size=N))
    print(name,val[0],np.linalg.norm(fn(vec[:,0])-val[0]*vec[:,0]),flush=True)
    if name=='rank67_old':assert abs(val[0]-.15374723740100812)<1e-9
def apply(x):return (rank-9-E)*x+C@x-(D@x-C@(C@x))/d9-(1/d-1/d9)*(G6@x)-(1/d7-1/d9)*(G7@x)-(1/d8-1/d9)*(G8@x)

A=LinearOperator((N,N),matvec=apply,dtype=float)
vals,vec=eigsh(A,k=1,which='SA',tol=1e-11,maxiter=2000,v0=np.random.default_rng(71229).normal(size=N))
y=vec[:,0];res=np.linalg.norm(apply(y)-vals[0]*y)
un={}
for (m,n),j in lookup.items():
    a=y[j]/squ[j]
    for i,k in enumerate(n):
        if k:
            nn=list(n);nn[i]-=1;key=(m,tuple(nn));un[key]=un.get(key,0.)+a*math.sqrt(k/8)
unorm=math.sqrt(sum(x*x for x in un.values()))
print("decision",json.dumps(dict(eig=float(vals[0]),res=float(res),uniform_lowering=unorm,d=d,seconds=time.monotonic()-START,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)),flush=True)
if vals[0]<-.02:
    qq=[round(y[i]/squ[i]*math.sqrt(math.prod(f(k) for k in n))*1e8) for i,(m,n) in enumerate(reps)]
    print("witness",json.dumps(qq),flush=True)
