"""Soft-mode analysis of an exact ground state.
Triplet channel: A_v = sum_i v_i Sz_i.   Singlet channel: B_w = sum_b w_b (S_i.S_j - <S_i.S_j>).
For each, minimise omega = <A(H-E)A>/<AA> over the pattern, then spread sigma^2 = <A(H-E)^2 A>/<AA> - omega^2.
omega bounds the channel gap from above, and some level lies within sigma of omega (both exact statements)."""
import ctypes, numpy as np, scipy.linalg as sl, os, time
_l=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libed.so'))
P=ctypes.c_void_p; dp=np.ctypeslib.ndpointer(np.float64,flags='C'); ip=np.ctypeslib.ndpointer(np.int32,flags='C'); I=ctypes.c_int; L=ctypes.c_int64
_l.basis_new.restype=P; _l.basis_new.argtypes=[I,I]; _l.basis_dim.restype=L; _l.basis_dim.argtypes=[P]; _l.basis_free.argtypes=[P]
_l.matvec.argtypes=[P,I,ip,ip,dp,dp,dp]; _l.szmul.argtypes=[P,dp,dp,dp]; _l.szcorr.argtypes=[P,dp,dp]
_l.dot.restype=ctypes.c_double; _l.dot.argtypes=[L,dp,dp]; _l.axpy.argtypes=[L,ctypes.c_double,dp,dp]
dot=lambda x,y:_l.dot(x.size,x,y)
def axpy(a,x,y): _l.axpy(x.size,a,x,y)

class Ham:
    def __init__(s,N,bonds,nup=None):
        s.N=N; s.b=_l.basis_new(N,N//2 if nup is None else nup); s.dim=_l.basis_dim(s.b)
        s.bi=np.array([b[0] for b in bonds],np.int32); s.bj=np.array([b[1] for b in bonds],np.int32); s.J=np.array([b[2] for b in bonds],float)
    def __del__(s): _l.basis_free(s.b)
    def mv(s,x):
        y=np.empty_like(x); _l.matvec(s.b,len(s.J),s.bi,s.bj,s.J,x,y); return y
    def bond(s,i,j,x):
        y=np.empty_like(x); _l.matvec(s.b,1,np.array([i],np.int32),np.array([j],np.int32),np.ones(1),x,y); return y
    def sz(s,v,x):
        y=np.empty_like(x); _l.szmul(s.b,np.ascontiguousarray(v,dtype=float),x,y); return y
    def corr(s,x):
        C=np.empty((s.N,s.N)); _l.szcorr(s.b,x,C); return C

def lanczos(h,x0,m=200,tol=1e-11,vec=False,orth=None):
    """Lowest level reachable from x0. Returns E, weight of that level in x0, (alpha,beta), vector."""
    def run(coef=None,mm=m):
        v=x0/np.sqrt(dot(x0,x0)); vp=None; al=[];be=[]; out=None if coef is None else coef[0]*v; last=None
        for k in range(mm):
            w=h.mv(v)
            if vp is not None: axpy(-be[-1],vp,w)
            a=dot(v,w); axpy(-a,v,w)
            if orth is not None: axpy(-dot(orth,w),orth,w)
            al.append(a); b=np.sqrt(dot(w,w))
            if coef is None and (k%5==4 or b<1e-9 or k==mm-1):
                e,u=sl.eigh_tridiagonal(al,be); 
                if (last is not None and abs(e[0]-last)<tol*max(1,abs(e[0]))) or b<1e-9: be.append(b); break
                last=e[0]
            be.append(b)
            if k+1==mm: break
            vp=v; w/=b; v=w
            if coef is not None: axpy(coef[k+1],v,out)
        return al,be,out
    al,be,_=run(); n=len(al); e,u=sl.eigh_tridiagonal(al,be[:n-1])
    x=None
    if vec:
        _,_,x=run(u[:,0],n); x/=np.sqrt(dot(x,x))
    return e[0],u[0,0]**2,(np.array(al),np.array(be[:n-1])),x

def level(h,E,x,a,zmin=1e-4):
    """Lowest level above the ground state that carries weight > zmin in a|0>."""
    axpy(-dot(x,a),x,a)
    _,_,(al,be),_=lanczos(h,a,150,1e-11,orth=x); e,u=sl.eigh_tridiagonal(al,be); z=u[0]**2; k=np.flatnonzero(z>zmin)[0]
    near=np.abs(e-e[k])<1e-6; return e[k],float(z[near].sum()),(al,be)

def ground(h,seed=0):
    rng=np.random.default_rng(seed); x=rng.standard_normal(h.dim)
    e,_,_,x=lanczos(h,x,400,1e-13,True)
    e,_,_,x=lanczos(h,x,60,1e-14,True)
    r=h.mv(x); axpy(-e,x,r); return e,x,np.sqrt(dot(r,r))

def gen(M0,M1,cut=1e-8):
    s,U=np.linalg.eigh(M0); k=s>cut*s.max(); X=U[:,k]/np.sqrt(s[k]); w,Y=np.linalg.eigh(X.T@M1@X); return w,X@Y

def triplet(h,E,x):
    N=h.N; C=h.corr(x); Lp=np.zeros((N,N))
    for i,j,J in zip(h.bi,h.bj,h.J):
        c=-J*C[i,j]; Lp[i,i]+=c;Lp[j,j]+=c;Lp[i,j]-=c;Lp[j,i]-=c   # <A(H-E)A>=sum_b J(-c_b/3)(vi-vj)^2, C=c/3
    w,V=gen(C,Lp); v=V[:,0]; 
    a=h.sz(v,x); n=dot(a,a); r=h.mv(a); axpy(-E,a,r); m1=dot(a,r)/n; m2=dot(r,r)/n
    e1,Z,(al,be)=level(h,E,x,a)
    return dict(omega=w[0],check=m1,sigma=np.sqrt(max(m2-m1*m1,0)),gap=e1-E,Z=Z,deg=int((w<w[0]*(1+1e-6)).sum()),
        levels=w[:6].tolist(),v=(v/np.abs(v).max()).round(5).tolist(),alpha=(al[:40]-E).tolist(),beta=be[:40].tolist(),
        S2max=float(np.linalg.eigvalsh(C)[-1]*3/N),vol=float((C**2).sum()*16/N)),C

def singlet(h,E,x,maxgb=7):
    nb=len(h.J)
    if 2*nb*h.dim*8/1e9>maxgb: return None
    B=np.empty((nb,h.dim)); W=np.empty((nb,h.dim)); e=np.empty(nb)
    for k in range(nb):
        y=h.bond(h.bi[k],h.bj[k],x); e[k]=dot(x,y); axpy(-e[k],x,y); B[k]=y; r=h.mv(y); axpy(-E,y,r); W[k]=r
    M0=B@B.T; M1=B@W.T; M1=(M1+M1.T)/2; w,V=gen(M0,M1,1e-7); u=V[:,0]
    a=np.ascontiguousarray(u@B); r=u@W; n=dot(a,a); m1=dot(a,r)/n; m2=dot(r,r)/n
    e1,Z,(al,be)=level(h,E,x,a)
    return dict(omega=w[0],sigma=np.sqrt(max(m2-m1*m1,0)),gap=e1-E,Z=Z,deg=int((w<w[0]*(1+1e-5)).sum()),levels=w[:6].tolist(),
        w=(u/np.abs(u).max()).round(4).tolist(),bond=e.round(8).tolist(),chi=float(np.linalg.eigvalsh(M0)[-1]/nb))

def triples(N,bonds):
    """Triangles of the interaction graph if there are any, else all two-bond paths."""
    adj=[set() for _ in range(N)]; Jm=max(b[2] for b in bonds)
    for i,j,J in bonds: adj[i].add(j); adj[j].add(i)
    t=sorted({tuple(sorted((i,j,k))) for i in range(N) for j in adj[i] for k in adj[i]&adj[j]})
    if not t: t=[(i,j,k) for j in range(N) for i in adj[j] for k in adj[j] if i<k]
    return t

def chiral(h,E,x,bonds,maxgb=6):
    """S_i.(S_j x S_k), built as the commutator of two bond operators (real and antisymmetric)."""
    t=triples(h.N,bonds); nt=len(t)
    if nt>160 or 2*nt*h.dim*4/1e9>maxgb: return None
    B=np.empty((nt,h.dim),np.float32); W=np.empty_like(B)
    for n,(i,j,k) in enumerate(t):
        y=h.bond(i,j,h.bond(j,k,x)); axpy(-1.,h.bond(j,k,h.bond(i,j,x)),y); axpy(-dot(x,y),x,y)
        B[n]=y; r=h.mv(y); axpy(-E,y,r); W[n]=r
    M0=(B@B.T).astype(float); M1=(B@W.T).astype(float); M1=(M1+M1.T)/2
    if M0.max()<1e-9: return None
    w,V=gen(M0,M1,1e-4); u=V[:,0]
    a=np.ascontiguousarray(u@B).astype(float); r=u@W; n=dot(a,a); m1=dot(a,r)/n; m2=dot(r,r)/n
    e1,Z,_=level(h,E,x,a)
    return dict(omega=w[0],sigma=np.sqrt(max(m2-m1*m1,0)),gap=e1-E,Z=Z,deg=int((w<w[0]*(1+1e-3)).sum()),levels=w[:6].tolist(),
        triples=[list(q) for q in t],w=(u/np.abs(u).max()).round(3).tolist())

def analyse(N,bonds,sing=True,chi=True):
    t0=time.time(); h=Ham(N,bonds); E,x,res=ground(h); out=dict(N=N,nb=len(bonds),E=E,e=E/N,res=res)
    out['T'],C=triplet(h,E,x); out['S2']=float(C.sum()*3)
    if sing: out['S']=singlet(h,E,x)
    if chi: out['X']=chiral(h,E,x,bonds)
    h1=Ham(N,bonds,N//2+1); e1,_,_,_=lanczos(h1,np.random.default_rng(1).standard_normal(h1.dim),300,1e-11); out['gap1']=e1-E
    out['time']=time.time()-t0; return out
