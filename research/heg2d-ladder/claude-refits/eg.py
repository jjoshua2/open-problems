import ctypes, numpy as np, os
H=os.path.dirname(os.path.abspath(__file__)); lib=ctypes.CDLL(H+'/liblayer.so')
d=ctypes.c_double; P=lambda a:a.ctypes.data_as(ctypes.c_void_p)
lib.cell.restype=d; lib.logpsi.restype=d; lib.coregrad.restype=d
CAP=4.
PW=np.array([1.,1.25,1.5,2.,2.5,3.,3.5,4.,5.,7.])
NB=44; NW=len(PW); NL=37+NW; NF=NL+78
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
        s.lay=(pP,pQ,sW,pF,cU); lib.settri(P(np.zeros(78)),d(CAP),d(0.)); lib.layer(*[d(v) for v in s.lay])
    def coef(s,p=None):
        pP,pQ,sW,pF,cU=s.lay if p is None else ((p,)*4+(1.,) if np.isscalar(p) else p); c=s.base.copy(); c[33]=pP; c[34]=1/pQ; c[35]=pF; c[36]=cU; c[37+int(np.argmin(abs(PW-sW)))]=1; assert np.min(abs(PW-sW))<1e-12; return c
    def logpsi(s,x):
        y=np.zeros(2*s.n); lj=d(); v=lib.logpsi(P(x),P(y),ctypes.byref(lj)); return v,y,lj.value
    def grad(s,x,jac=0.):
        g=np.zeros(2*s.n); return lib.coregrad(P(x),P(g),d(jac)),g
    def hmc(s,X,nt,nl,eps,seed):
        lp=np.zeros(len(X)); st=np.zeros(3); lib.hmc(len(X),P(X),P(lp),nt,nl,d(eps),ctypes.c_uint64(seed),P(st)); return lp,st
    def measure(s,X,c=None,mask=None):
        """Potential, features, Laplacians and Gram matrix per walker; with c, also d log psi and d(local energy, uHa per electron) by the backflow parameters in mask."""
        W=len(X); V=np.zeros(W);h=np.zeros((W,NF));l=np.zeros((W,NF));G=np.zeros((W,NF,NF));oe=np.zeros((W,NB));Y=np.zeros_like(X); de=np.zeros((W,NB)); mk=None
        if c is not None: mk=np.ascontiguousarray(s.mask() if mask is None else mask,np.int32); c=np.ascontiguousarray(c)
        lib.measure(W,P(X),len(PW),P(PW),P(V),P(h),P(l),P(G),P(oe),P(Y),None if mk is None else P(mk),None if mk is None else P(c),P(de)); return dict(V=V,h=h,l=l,G=G,oe=oe,Y=Y,dEe=de*1e6/s.n)
    def mask(s):   # active backflow parameters: polynomial (8 per spin), plane waves (8 per spin), bounded vectors (6 widths per spin)
        m=np.ones(NB,np.int32)
        if s.ns==1: m[8:16]=0; m[24:32]=0; m[33::2]=0
        return m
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
    sp=bf=z=None
    if path and path!='pack': z=np.load(path); c=z['c'].copy(); eta=z['eta'].copy(); sp=z['sp'] if 'sp' in z else None; bf=z['bf'] if 'bf' in z else None
    ct=float(z['ct']) if z is not None and 'ct' in z else float(os.environ.get('CTANH','0'))
    setcoef(g,c,eta,sp,bf,ct); return c,eta
def start(g,W,seed):
    r=np.random.default_rng(seed); n=g.n; X=[]; m=int(np.ceil(np.sqrt(n)))
    for _ in range(W): # random sites of a jittered m x m grid
        c=np.array([(a,b) for a in range(m) for b in range(m)],float); c=c[r.permutation(m*m)[:n]]
        X.append(((c+r.uniform(-.35,.35,c.shape))/m*g.L).ravel())
    return np.array(X)
SPEED=np.tile([0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325],(2,1))
def setcoef(g,c,eta=None,sp=None,bf=None,ct=0.):
    """Make the sampler use an arbitrary coefficient vector of the linear features (all W(p) terms allowed)."""
    Lc=g.Lc; sc=Lc**3*Lc**np.r_[0,np.arange(2,9)]; q=dict(g.q); q['u_par']=c[1:9]/sc; q['u_anti']=c[9:17]/sc; q['p']=c[17:25].copy(); ps=c[25:33].copy()
    if eta is not None: q['eta_par'],q['eta_anti']=eta[0],eta[1]
    def full(f,gm): return np.r_[f[0],(3*Lc**2*f[0]-gm)/Lc**3,f[1:]]
    cu=np.array([full(q['u_par'],1/3),full(q['u_anti'],1.)]); ce=np.array([q['eta_par'],q['eta_anti']]); pc=q['p']
    g.sp=SPEED.copy() if sp is None else np.array(sp,float)
    lib.setup(g.n,g.ns,g.prof,d(g.rs),P(cu),P(ce),P(pc),P(ps),d(Lc)); cw=np.ascontiguousarray(c[37:NL]); lib.layerw(d(c[33]),d(1/c[34] if c[34] else 1e30),len(PW),P(PW),P(cw),d(c[35]),d(c[36])); g.ct=float(ct); lib.settri(P(np.ascontiguousarray(c[NL:])),d(CAP),d(g.ct)); lib.setspeed(P(g.sp)); g.bf=np.zeros(28) if bf is None else np.array(bf,float); lib.setback(P(g.bf))

def etascale(g): return g.Lc**-3*g.Lc**-np.arange(8.)   # eta coefficient of ((x-1)^3 x^l), x=r/Lc, times this = stored coefficient
def export(g,c,eta,path):
    """Write the coefficients as the parameter file of state_refit.py, which has neither the extra backflow nor changed map speeds."""
    assert not g.bf.any() and np.array_equal(g.sp,SPEED)
    Lc=g.Lc; sc=Lc**3*Lc**np.r_[0,np.arange(2,9)]; np.savez(path,u_par=c[1:9]/sc,u_anti=c[9:17]/sc,eta_par=eta[0],eta_anti=eta[1],p=c[17:25],ps=c[25:33],cutoff=Lc,layer=np.array([c[33],c[34],c[35]]),wmix=c[37:NL],tri=c[NL:],tcap=g.ct if g.ct>0 else 1e9,prof=float(g.prof),cell=np.array([g.n//g.ns,g.n-g.n//g.ns,g.rs])); assert c[0]==1 and c[36]==1

