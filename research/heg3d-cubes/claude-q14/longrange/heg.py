import ctypes, numpy as np, os
H=os.path.dirname(os.path.abspath(__file__)); lib=ctypes.CDLL(H+'/libsjb.so'); D=ctypes.c_double; P=lambda a:a.ctypes.data_as(ctypes.c_void_p); lib.grad1.restype=D
KU,KE,NB,NC,NT=9,8,4,8,36; IU=np.triu_indices(8)
def halfset(mmax=6):
    m=np.array([(a,b,c) for a in range(-mmax,mmax+1) for b in range(-mmax,mmax+1) for c in range(-mmax,mmax+1)]); m=m[[tuple(v)>(0,0,0) for v in m]]; e=(m**2).sum(1); o=np.lexsort((m[:,2],m[:,1],m[:,0],e)); return m[o],e[o]
class Gas:
    """Raw coefficient vector c: u same[9], u opp[9] (basis (x-1)^3 x^k), pc[S], ps[S], T upper triangle[36], eta same[8], eta opp[8]."""
    def __init__(s,n,rs,ns=8,kapL=8.,cap=2.):
        s.cap=cap; lib.setcap(D(cap))
        s.n,s.rs,s.ns=n,rs,ns; s.L=(n*4*np.pi/3)**(1/3)*rs; s.Lc=s.L/2; m,e=halfset(); q=2*np.pi/s.L
        nk=(n//2-1)//2; assert e[nk-1]<e[nk]; s.k=m[:nk]*q; sh=np.unique(e)[:ns]; keep=np.isin(e,sh); s.G=m[keep]*q; s.sh=np.searchsorted(sh,e[keep]).astype(np.int32)
        k=np.ascontiguousarray(s.k,float); G=np.ascontiguousarray(s.G,float); lib.setup(n,D(s.L),D(s.Lc),ns,len(G),P(G),P(s.sh),nk,P(k),D(kapL)); s.nf=lib.nfeat()
        o=np.cumsum([0,KU,KU,ns,ns,NT,KE,KE,ns,ns]); s.sl=dict(zip(('up','ua','pc','ps','T','ep','ea','bc','bs'),[slice(a,b) for a,b in zip(o,o[1:])])); assert o[-1]==s.nf
        # free parameters: cusp fixes the x^1 term of u; c = c0 + B th
        s.c0=np.zeros(s.nf); s.c0[1]=-.25*s.Lc; s.c0[KU+1]=-.5*s.Lc
        cols=[]; lab=[]
        for j in range(s.nf):
            if j in (1,KU+1): continue
            v=np.zeros(s.nf); v[j]=1
            if j in (0,KU): v[j+1]=3
            cols.append(v); lab.append(next(k for k,z in s.sl.items() if z.start<=j<z.stop))
        s.B=np.array(cols).T; s.lab=np.array(lab)
    def noslope(s): # like-spin backflow with zero slope at contact: e1 = 3 e0
        j=s.sl['ep'].start; a=np.flatnonzero((s.B[j]!=0))[0]; b=np.flatnonzero(s.B[j+1]!=0)[0]; s.B[j+1,a]=3; s.B=np.delete(s.B,b,1); s.lab=np.delete(s.lab,b)
    def set(s,th):
        c=s.c0+s.B@th; s.c=c; T=np.zeros((8,8)); T[IU]=c[s.sl['T']]; T=np.ascontiguousarray(T+np.triu(T,1).T); lib.setpar(P(np.r_[c[s.sl['up']],c[s.sl['ua']]]),P(np.r_[c[s.sl['ep']],c[s.sl['ea']]]),P(c[s.sl['pc']].copy()),P(c[s.sl['ps']].copy()),P(T)); lib.setpb(P(c[s.sl['bc']].copy()),P(c[s.sl['bs']].copy())); s.th=th.copy(); return c
    def grad(s,x): g=np.zeros(3*s.n); return lib.grad1(P(x),P(g)),g
    def measure(s,X):
        o=np.zeros((len(X),4)); F=np.zeros((len(X),s.nf)); lib.measure(len(X),P(X),P(o),P(F)); u=1e6/s.n; return dict(E=u*(o[:,0]-.5*(o[:,1]+o[:,2])),V=u*o[:,0],Kl=-.5*u*(o[:,1]+o[:,2]),Kg=.5*u*o[:,2],lp=o[:,3],O=F@s.B)
    def hmc(s,X,nt,nl,eps,seed): lp=np.zeros(len(X)); st=np.zeros(1); lib.hmc(len(X),P(X),P(lp),nt,nl,D(eps),ctypes.c_uint64(seed),P(st)); return lp,st[0]
    def kick(s,X,seed): # a few Metropolis moves: they free walkers next to a node, where Hamiltonian moves are rejected
        la=np.zeros(len(X)); a=np.zeros(len(X)); lib.metro(len(X),P(X),P(la),6,D(.04*s.rs*(114/s.n)**.5),0,ctypes.c_uint64(seed),P(a)); return a.mean()
    def start(s,W,seed):
        r=np.random.default_rng(seed); q=int(np.ceil(s.n**(1/3))); c=np.array([(a,b,d) for a in range(q) for b in range(q) for d in range(q)],float); return np.array([((c[r.permutation(q**3)[:s.n]]+r.uniform(-.3,.3,(s.n,3)))/q*s.L).ravel() for _ in range(W)])
    def fit(s,u,sp,var):
        """least squares of radial function u(r) onto free coefficients; sp 'up','ua','ep','ea'"""
        x=np.linspace(.01,1,400); K=s.sl[sp].stop-s.sl[sp].start; M=((x-1)**3)[:,None]*x[:,None]**np.arange(K); j=np.flatnonzero(s.lab==sp); y=u(x*s.Lc)-M@s.c0[s.sl[sp]]; A=M@s.B[s.sl[sp]][:,j]; w=x; return j,np.linalg.lstsq(np.vstack([A*w[:,None],1e-4*np.eye(len(j))]),np.r_[y*w,np.zeros(len(j))],rcond=None)[0]
    def carry(s,z,n0,rs0,scale=1.,p=True):
        """start from a packaged sibling file (n0 electrons, rs0); radial functions keep their shape in r/rs"""
        L0=(n0*4*np.pi/3)**(1/3)*rs0; l0=L0/2; th=np.zeros(s.B.shape[1]); f=rs0/s.rs
        pol=lambda c:(lambda r:np.where(r*f<l0,(np.minimum(r*f,l0)-l0)**3*np.polyval(c[::-1],np.minimum(r*f,l0)),0))
        for sp,key,gm in (('up','u_par',.25),('ua','u_anti',.5),('ep','eta_par',0),('ea','eta_anti',0)):
            c=np.asarray(z[key]); c=np.r_[c[0],(3*l0**2*c[0]-gm)/l0**3,c[1:]] if gm else c; h=pol(c); a=scale if gm else 1.; j,v=s.fit(lambda r:a*h(r),sp,None); th[j]=v
        if p: th[np.flatnonzero(s.lab=='pc')[:4]]=np.asarray(z['p'])*n0/s.n
        return th
def warm(g,X,nl,eps,seed,rounds=8,verbose=True):
    """equilibrate; walkers stuck next to a node are replaced by copies of others, in warm-up only"""
    last=None
    for j in range(rounds):
        f=(.05,.15,.4,.7)[j] if j<4 else 1; lp,a=g.hmc(X,10,nl,eps*f,seed*1000+j)
        if 2<=j<=5:
            s=np.median(abs(lp-np.median(lp)))*1.48; bad=(lp<np.median(lp)-8*s-5)|(lp==last); ok=np.flatnonzero(~bad); X[bad]=X[np.random.default_rng(seed+j).choice(ok,bad.sum())]
        else: bad=np.zeros(1)
        last=lp.copy()
        if verbose: print('warm',j,lp.mean().round(2),lp.std().round(2),lp.min().round(1),'acc',round(a,2),'moved',int(bad.sum()),flush=True)
    return X
def transfer(g,f):
    """start cell g from an optimized th file of another size (same rs): radial functions of r, shell terms as functions of |G|"""
    z=np.load(f); n0,rs0=int(z['n']),float(z['rs']); L0=(n0*4*np.pi/3)**(1/3)*rs0; l0=L0/2; ns=len(z['ns_']) if 'ns_' in z else 8; c=z['c']; K=[KU,KU,ns,ns,NT,KE,KE]; o=np.cumsum([0]+K); part=dict(zip(('up','ua','pc','ps','T','ep','ea'),[c[a:b] for a,b in zip(o,o[1:])])); th=np.zeros(g.B.shape[1]); sc=g.rs/rs0
    for sp in ('up','ua','ep','ea'):
        w=part[sp]; j,v=g.fit(lambda r:np.where(r/sc<l0,(np.minimum(r/sc/l0,1)-1)**3*np.polyval(w[::-1],np.minimum(r/sc/l0,1)),0),sp,None); th[j]=v
    e=np.unique(halfset()[1]); k0=np.sqrt(e[:ns])/L0*sc; k1=np.sqrt(e[:g.ns])/g.L*sc
    for sp in ('pc','ps'): th[g.lab==sp]=np.interp(k1,k0/1.,part[sp])*n0/g.n
    x=np.linspace(.01,1,300); B=((x-1)**3)[:,None]*x[:,None]**np.arange(4); y=np.minimum(x*g.Lc/sc/l0,1); O=((y-1)**3)[:,None]*y[:,None]**np.arange(4); A=np.linalg.lstsq(B*x[:,None],O*x[:,None],rcond=None)[0].T; A=np.kron(np.eye(2),A)
    T=np.zeros((8,8)); T[IU]=part['T']; T=T+np.triu(T,1).T; T=A.T@T@A/sc**2*1.; th[g.lab=='T']=T[IU]
    return th
