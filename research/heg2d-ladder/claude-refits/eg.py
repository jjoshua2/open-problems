import ctypes, numpy as np, os
H=os.path.dirname(os.path.abspath(__file__)); lib=ctypes.CDLL(H+'/liblayer.so')
d=ctypes.c_double; P=lambda a:a.ctypes.data_as(ctypes.c_void_p)
lib.cell.restype=d; lib.logpsi.restype=d; lib.coregrad.restype=d
CAP=4.
PW=np.array([1.,1.25,1.5,2.,2.5,3.,3.5,4.,5.,7.])
NW=len(PW); NL=37+NW; NF=NL+78
class Gas:
    def __init__(s,rs,params,n=114,ns=2,prof=None):
        q={k:np.asarray(v,float) for k,v in params.items()}; s.n,s.ns,s.rs,s.q=n,ns,rs,q; s.prof=int(ns==1) if prof is None else prof   # wavelength profile: 1 is x, 0 is x - x^2/3
        Lc=float(q['cutoff']); s.Lc=Lc
        def full(f,g): return np.r_[f[0],(3*Lc**2*f[0]-g)/Lc**3,f[1:]]
        cu=np.array([full(q['u_par'],1/3),full(q['u_anti'],1.)]); ce=np.array([q['eta_par'],q['eta_anti']])
        ps=np.zeros(8); ps[:len(q.get('ps',[]))]=q.get('ps',[])
        assert np.all(np.asarray(q.get('w',0.))==0)
        lib.setup(n,ns,s.prof,d(rs),P(cu),P(ce),P(q['p'].copy()),P(ps),d(Lc)); s.L=lib.cell(); s.ps=ps
        # linear coefficients of the features
        sc=Lc**3*Lc**np.r_[0,np.arange(2,9)]
        s.base=np.zeros(NF); s.base[0]=1; s.base[1:9]=q['u_par']*sc; s.base[9:17]=q['u_anti']*sc; s.base[17:25]=q['p']; s.base[25:33]=ps
    def layer(s,pP,pQ=None,sW=None,pF=None,cU=1.):
        pQ=pP if pQ is None else pQ; sW=pP if sW is None else sW; pF=pP if pF is None else pF
        s.lay=(pP,pQ,sW,pF,cU); lib.settri(P(np.zeros(78)),d(CAP)); lib.layer(*[d(v) for v in s.lay])
    def coef(s,p=None):
        pP,pQ,sW,pF,cU=s.lay if p is None else ((p,)*4+(1.,) if np.isscalar(p) else p); c=s.base.copy(); c[33]=pP; c[34]=1/pQ; c[35]=pF; c[36]=cU; c[37+int(np.argmin(abs(PW-sW)))]=1; assert np.min(abs(PW-sW))<1e-12; return c
    def logpsi(s,x):
        y=np.zeros(2*s.n); lj=d(); v=lib.logpsi(P(x),P(y),ctypes.byref(lj)); return v,y,lj.value
    def grad(s,x,jac=0.):
        g=np.zeros(2*s.n); return lib.coregrad(P(x),P(g),d(jac)),g
    def hmc(s,X,nt,nl,eps,seed):
        lp=np.zeros(len(X)); st=np.zeros(3); lib.hmc(len(X),P(X),P(lp),nt,nl,d(eps),ctypes.c_uint64(seed),P(st)); return lp,st
    def measure(s,X,var=None,c=None):
        W=len(X); V=np.zeros(W);h=np.zeros((W,NF));l=np.zeros((W,NF));G=np.zeros((W,NF,NF));oe=np.zeros((W,16));Y=np.zeros_like(X)
        nv=0 if var is None else len(var); Va=np.zeros((W,max(nv,1),4)); cv=np.ascontiguousarray(var) if nv else np.zeros(16); cf=np.ascontiguousarray(c) if nv else np.zeros(NF); lib.measure(W,P(X),len(PW),P(PW),P(V),P(h),P(l),P(G),P(oe),P(Y),nv,P(cv),P(cf),P(Va)); return dict(V=V,h=h,l=l,G=G,oe=oe,Y=Y,var=Va)
    def energy(s,m,c):   # local energy in uHa per electron and log psi
        return 1e6/s.n*(m['V']-.5*(m['l']@c+np.einsum('wij,i,j->w',m['G'],c,c))), m['h']@c
def cell(name):
    """'114b10' -> (114 electrons, 2 spin species, rs 10); '113p5' -> (113, 1, 5)."""
    import re; m=re.fullmatch(r'(\d+)([bp])([\d.]+)',name); return int(m[1]),2 if m[2]=='b' else 1,float(m[3])
def load(name,w='/home/claude/w/ent/'):
    n,ns,rs=cell(name); return Gas(rs,dict(np.load(f'{w}{name}/params.npz')),n,ns,1 if name=='42b10' else None)
def pack(g,name):
    """Coefficients of the packaged entry: layer strength 1 + rs/20, 1.5 at rs 5 and 50 on 114. The base-only entry 114b20 has no map, so its start is the same base with the usual layer."""
    if name=='42b10': g.layer(1.5); c=g.coef(); c[35]=.75; c[37+int(np.argmin(abs(PW-1.5)))]=-.5; return c
    p=1+g.rs/20; p=1.5 if name in ('114b5','114b50') else p; g.layer(p); return g.coef()
def coefs(g,name,path=None):
    """(c, eta) from a coefficient file, or the packaged ones; also points the sampler at them."""
    c=pack(g,name); eta=np.array([g.q['eta_par'],g.q['eta_anti']])
    if path and path!='pack': z=np.load(path); c=z['c'].copy(); eta=z['eta'].copy()
    setcoef(g,c,eta); return c,eta
def start(g,W,seed):
    r=np.random.default_rng(seed); n=g.n; X=[]; m=int(np.ceil(np.sqrt(n)))
    for _ in range(W): # random sites of a jittered m x m grid
        c=np.array([(a,b) for a in range(m) for b in range(m)],float); c=c[r.permutation(m*m)[:n]]
        X.append(((c+r.uniform(-.35,.35,c.shape))/m*g.L).ravel())
    return np.array(X)
def setcoef(g,c,eta=None):
    """Make the sampler use an arbitrary coefficient vector of the linear features (all W(p) terms allowed)."""
    Lc=g.Lc; sc=Lc**3*Lc**np.r_[0,np.arange(2,9)]; q=dict(g.q); q['u_par']=c[1:9]/sc; q['u_anti']=c[9:17]/sc; q['p']=c[17:25].copy(); ps=c[25:33].copy()
    if eta is not None: q['eta_par'],q['eta_anti']=eta[0],eta[1]
    def full(f,gm): return np.r_[f[0],(3*Lc**2*f[0]-gm)/Lc**3,f[1:]]
    cu=np.array([full(q['u_par'],1/3),full(q['u_anti'],1.)]); ce=np.array([q['eta_par'],q['eta_anti']]); pc=q['p']
    lib.setup(g.n,g.ns,g.prof,d(g.rs),P(cu),P(ce),P(pc),P(ps),d(Lc)); cw=np.ascontiguousarray(c[37:NL]); lib.layerw(d(c[33]),d(1/c[34] if c[34] else 1e30),len(PW),P(PW),P(cw),d(c[35]),d(c[36])); lib.settri(P(np.ascontiguousarray(c[NL:])),d(CAP))

def etascale(g): return g.Lc**-3*g.Lc**-np.arange(8.)   # eta coefficient of ((x-1)^3 x^l), x=r/Lc, times this = stored coefficient
def eta_derivs(g,X,c,eta,delta=2e-3):
    """d(local energy)/d(scaled eta) by central differences of the determinant part only; uHa per electron."""
    sc=np.tile(etascale(g),2); e0=np.r_[eta[0],eta[1]]; var=np.array([e0+s*delta*sc[j]*np.eye(16)[j] for j in range(16) for s in (1,-1)]+[e0]); m=g.measure(X,var,c); v=m['var']; r=c.copy(); r[0]=0
    E=-.5e6/g.n*(v[:,:,1]+v[:,:,2]+2*v[:,:,3]); return (E[:,0:32:2]-E[:,1:32:2])/(2*delta),(v[:,0:32:2,0]-v[:,1:32:2,0])/(2*delta),m
def export(g,c,eta,path):
    """Write the coefficients as the parameter file of state_refit.py."""
    Lc=g.Lc; sc=Lc**3*Lc**np.r_[0,np.arange(2,9)]; np.savez(path,u_par=c[1:9]/sc,u_anti=c[9:17]/sc,eta_par=eta[0],eta_anti=eta[1],p=c[17:25],ps=c[25:33],cutoff=Lc,layer=np.array([c[33],c[34],c[35]]),wmix=c[37:NL],tri=c[NL:],prof=float(g.prof),cell=np.array([g.n//g.ns,g.n-g.n//g.ns,g.rs])); assert c[0]==1 and c[36]==1
