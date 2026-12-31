"""(a) 8-spin test of the matching formula on isotropic states; (b) every Gram / ground-state block of the author's tables at 4x4
against direct state vectors: the ground state and the 3-fold degenerate next level (mixed over the whole multiplet)."""
import sys; sys.dont_write_bytecode=True
sys.path.insert(0,'../..')
import itertools,time
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
X=np.array([[0,1],[1,0]],complex);Yp=np.array([[0,-1j],[1j,0]]);Zp=np.diag([1,-1]).astype(complex)
def app(v,s,a,n):
    st=np.arange(1<<n); sg=1-2*((st>>s)&1)
    if a==2: return v*sg
    w=v if a==0 else 1j*sg*v          # Y|0>=i|1>, Y|1>=-i|0>
    return w[st^(1<<s)]
def dot(v,a,b,n): 
    st=np.arange(1<<n); d=((st>>a)^(st>>b))&1
    return 2*v[np.where(d,st^(1<<a|1<<b),st)]-v
def match(s):
    if not s: yield (); return
    for i in range(1,len(s)):
        for r in match(s[1:i]+s[i+1:]): yield ((s[0],s[i]),)+r
M8=list(match(tuple(range(8))))
def loops(a,b):
    p=list(range(8))
    def f(x):
        while p[x]!=x:x=p[x]
        return x
    for x,y in a+b:p[f(x)]=f(y)
    return len({f(x) for x in range(8)})
G=np.array([[3.**loops(a,b) for b in M8] for a in M8]); ev=np.linalg.eigvalsh(G)
print('eigenvalues of the 105x105 matrix (rounded: count)',{int(round(x)):int((np.round(ev)==round(x)).sum()) for x in ev},'bound',105**.5*81/30)
GI=np.linalg.pinv(G,rcond=1e-10)
def eight(vecs,sites,n):
    val=[]
    for m in M8:
        t=0
        for v in vecs:
            u=v
            for a,b in m:u=dot(u,sites[a],sites[b],n)
            t+=np.vdot(v,u).real
        val.append(t/len(vecs))
    return GI@np.array(val)
# (a) complete-level projectors of random 8-spin Heisenberg models, singlets and higher spin
rng=np.random.default_rng(3); n=8; I=np.eye(256)
J=rng.normal(size=(8,8)); H=sum(J[a,b]*np.array([dot(e,a,b,n) for e in I]).T for a in range(8) for b in range(a)); w,U=np.linalg.eigh(H)
lv=[];i=0
while i<256:
    j=i
    while j<256 and w[j]-w[i]<1e-9:j+=1
    lv.append((i,j));i=j
worst=0;big=0
for mult in (1,3,5,7,9):
    a,b=[x for x in lv if x[1]-x[0]==mult][0]; vec=list(U[:,a:b].T.astype(complex)); y=eight(vec,list(range(8)),8); big=max(big,abs(y).max())
    for tr in range(400):
        c=sorted(rng.choice([0,1,2],size=8)) ; 
        if tr%2: 
            k=rng.multinomial(4,[1/3]*3)*2; c=[0]*k[0]+[1]*k[1]+[2]*k[2]
        ax=rng.permutation(c)
        t=0
        for v in vec:
            u=v
            for s,q in enumerate(ax):u=app(u,s,q,8)
            t+=np.vdot(v,u)
        t/=len(vec); f=sum(yy for yy,m in zip(y,M8) if all(ax[p]==ax[q] for p,q in m)); worst=max(worst,abs(t-f))
print('(a) 2000 strings on 8 spins, levels of spin 0..4: largest error of the matching formula %.1e; largest |y4| %.3f'%(worst,big),flush=True)
# (b)
import certify
from fractions import Fraction
v=sys.argv[1]; P=certify.problem('square',4,v,log=lambda *a,**k:None); L=4;n=16;j2=float(Fraction(v))
nn=[(x*4+y,((x+a)%4)*4+(y+b)%4,j) for x in range(4) for y in range(4) for a,b,j in((1,0,1),(0,1,1),(1,1,j2),(1,3,j2)) if j]
st=np.arange(1<<n); FL=[(np.where(((st>>a)^(st>>b))&1,st^(1<<a|1<<b),st),j) for a,b,j in nn]
def Hm(u): 
    u=np.asarray(u).ravel(); return sum(j/4*(2*u[f]-u) for f,j in FL)
E,V=eigsh(LinearOperator((1<<n,)*2,matvec=Hm,dtype=float),k=6,which='SA',tol=1e-11); o=np.argsort(E);E=E[o];V=V[:,o]; print('levels/N',E/16)
g0=[V[:,0]]; m=[i for i in range(1,6) if abs(E[i]-E[1])<1e-7]; lvl=[(E[0],g0),(E[1],[V[:,i] for i in m])]
sys.path.insert(0,'.')
eps=np.zeros((3,3,3))
for a,b,c in((0,1,2),(1,2,0),(2,0,1)): eps[a,b,c]=1; eps[a,c,b]=-1
R=range(3)
def Op(t,s,u):
    a=lambda q,x:app(u,q,x,n)
    A=lambda w:sum(c*__import__('functools').reduce(lambda r,qa:app(r,qa[0],qa[1],n),zip(s,ax),u) for c,ax in w if c)
    D=lambda f,c,d:(dot(f,c,d,n))
    if t==0:return 1j*app(u,s[0],2,n)
    if t==3:return u
    if t==4:return dot(u,*s,n)
    if t==1:return A([(eps[2,a,b],(a,b)) for a in R for b in R])
    if t==2:return 1j*app(dot(u,s[1],s[2],n),s[0],2,n)
    if t==5:return A([(1j*eps[a,b,c],(a,b,c)) for a in R for b in R for c in R])
    if t==6:return A([(1,(0,1)),(1,(1,0))])
    if t==7:return A([(1j*eps[c,a,b],(a,b,e)) for c,e in((0,1),(1,0)) for a in R for b in R])
    w=dot(u,s[2],s[3],n)
    if t==9:return dot(w,s[0],s[1],n)
    return Op(1 if t==10 else 6,s[:2],w)
sh=lambda s,r:tuple(((q//4+r//4)%4)*4+(q+r)%4 for q in s)
cache={}
for name,(e,vec) in zip(('ground','degenerate level x%d'%len(m)),lvl):
    cache={}; y=np.zeros(len(P.keys)); vec=[x.astype(complex) for x in vec]
    for i,k in enumerate(P.keys):
        k=int(k);pr=[]
        while k: pr.append((k>>9&511,k&511));k>>=18
        if len(pr)<4:
            for x in vec:
                u=x
                for ax,p in enumerate(pr):
                    for q in p:u=app(u,q,ax,n)
                y[i]+=np.vdot(x,u).real/len(vec)
        else:
            ss=tuple(sorted(q for p in pr for q in p))
            if ss not in cache: cache[ss]=eight(vec,ss,n)
            y[i]=cache[ss][M8.index(tuple(sorted(tuple(sorted(map(ss.index,p))) for p in pr)))]
    GG=P.blocks_of(y); print(name,'E/N error %.1e stationarity %.1e max|y4| %.3f'%(P.c@y-e/16,abs(P.B@y).max(),max(abs(y[P.most>1]))),flush=True)
    for b,gb in zip(P.blocks,GG):
        t0=time.time(); M=np.zeros((len(b.k),b.n,b.n),complex)
        for x in vec:
            K=np.zeros((len(b.k),b.n,1<<n),complex); O=np.empty((b.n,1<<n),complex)
            for j,(t,s) in enumerate(b.ops):
                for r in range(16):
                    u=Op(t,sh(s,r),x)
                    if r==0:O[j]=u
                    for kk in range(len(b.k)): K[kk,j]+=b.phase[r,kk]*u
            if b.kind:   # 2 O'(H-E)O with the author's scaling 4*unit*H
                O=np.array([8*P.unit*((Hm(q.real)+1j*Hm(q.imag))-e*q) for q in O])
            for kk in range(len(b.k)):M[kk]+=O.conj()@K[kk].T/len(vec)
            del K,O
        M*=(b.scale[:,None]*b.scale)
        err=max(abs((W.toarray().conj().T@M[kk]@W.toarray())-gb[kk]).max() for kk,W in enumerate(b.real))   # complex: also tests that the block is real
        size=max(abs(q).max() for q in gb); lo=min(np.linalg.eigvalsh(q)[0] for q in gb)
        print('  kind',b.kind,'n',b.n,'largest entry error %.1e of %.2g; least eigenvalue %.1e'%(err,size,lo),round(time.time()-t0),'s',flush=True)
