# Own implementation from the state equations (see claim X-refit-21p30-muse).
# 35-param capped three-electron SJB, HEG2D square_21_P_21_0_30.
import numpy as np
import jax, jax.numpy as jnp
from jax.scipy.special import erfc
jax.config.update('jax_enable_x64', True)

N = 21; RS = 30.0; L = float(np.sqrt(N*np.pi)*RS); LC = L/2; OMEGA = L*L
MS = (1,2,3,4,6); WS = (1.2,2.0,3.0); TCAP = 0.5
IU = np.triu_indices(N,1)
OFF = ~np.eye(N,dtype=bool)

def _half_shell(ns):
    m = np.array([(a,b) for a in range(-9,10) for b in range(-9,10)])
    e = (m**2).sum(1); m = m[np.lexsort((m[:,1],m[:,0],e))]
    occ = m[:ns]
    half = [v for v in occ if v[0]>0 or (v[0]==0 and v[1]>0)]
    return np.array(half,float).reshape(-1,2)*(2*np.pi/L)
KH = jnp.asarray(_half_shell(N))
def _shells():
    m = np.array([(a,b) for a in range(-3,4) for b in range(-3,4)])
    e = (m**2).sum(1)
    return [jnp.asarray(m[e==s]*(2*np.pi/L)) for s in (1,2,4,5)]
GSH = _shells()

def unpack(theta):
    return theta[:8], theta[8:16], theta[16:20], theta[20:35].reshape(3,5)

def _poly(r,c):
    # (r-Lc)^3 * sum_l c_l r^l for r<Lc else 0 ; c length 8 or 9
    val = c[-1] + 0.0*r
    for k in range(c.shape[0]-2,-1,-1):
        val = val*r + c[k]
    return jnp.where(r<LC,(r-LC)**3*val,0.0)

def _ucoeff(free,gamma):
    a1 = (3*LC**2*free[0]-gamma)/LC**3
    return jnp.concatenate([free[:1],a1[None],free[1:]])

def logabs(theta,x):
    u_par,eta_par,p,c3 = unpack(theta)
    r = x.reshape(N,2)
    d = r[:,None,:]-r[None,:,:]; d = d - L*jnp.round(d/L)
    r2 = jnp.sum(d**2,-1)
    dist = jnp.sqrt(jnp.where(OFF,r2,1.0))
    J = jnp.sum(_poly(dist,_ucoeff(u_par,1.0/3.0))[IU])
    dp = d[IU]
    for s,g in enumerate(GSH):
        J = J + p[s]*jnp.sum(jnp.cos(dp@g.T))
    eta = jnp.where(OFF,_poly(dist,eta_par),0.0)
    y = r + jnp.sum(eta[...,None]*d,axis=1)
    cut = jnp.where(OFF & (r2<LC**2),(1-r2/LC**2)**3,0.0)
    z = d[...,0]+1j*d[...,1]
    w_i = jnp.zeros(N)
    for wi,wrs in enumerate(WS):
        w = wrs*RS
        g = jnp.exp(-r2/(2*w*w))*cut
        zw = z/w; pw = jnp.ones_like(zw); powers={}
        for m in range(1,7):
            pw = pw*zw; powers[m]=pw
        for mi,m in enumerate(MS):
            t = g*powers[m]; Zi = jnp.sum(t,1)
            w_i = w_i - c3[wi,mi]*((Zi.real**2+Zi.imag**2)-jnp.sum(t.real**2+t.imag**2,1))/N
    J = J + jnp.sum(TCAP*jnp.tanh(w_i/TCAP))
    ph = y@KH.T
    A = jnp.concatenate([jnp.ones((N,1)),jnp.cos(ph),jnp.sin(ph)],1)
    s,l = jnp.linalg.slogdet(A)
    return J+l

def sign_logabs(theta,x):
    # sign via determinant only (Jastrow positive)
    u_par,eta_par,p,c3 = unpack(theta)
    r = x.reshape(N,2)
    d = r[:,None,:]-r[None,:,:]; d = d - L*jnp.round(d/L)
    r2 = jnp.sum(d**2,-1); dist = jnp.sqrt(jnp.where(OFF,r2,1.0))
    eta = jnp.where(OFF,_poly(dist,eta_par),0.0)
    y = r + jnp.sum(eta[...,None]*d,axis=1)
    ph = y@KH.T
    A = jnp.concatenate([jnp.ones((N,1)),jnp.cos(ph),jnp.sin(ph)],1)
    s,l = jnp.linalg.slogdet(A)
    return s

# ---- Ewald potential (2D, background), per electron ----
def _ewald_tables(kappa,rmax,gmax):
    R = np.array([(a,b) for a in range(-rmax,rmax+1) for b in range(-rmax,rmax+1)],float)*L
    m = np.array([(a,b) for a in range(-gmax,gmax+1) for b in range(-gmax,gmax+1)],float)
    m = m[np.sum(m**2,1)>0]
    G = m*(2*np.pi/L); gn = np.linalg.norm(G,axis=1)
    c = (2*np.pi/OMEGA)*np.array([float(erfc(v/(2*kappa))) for v in gn])/gn
    b = 2*np.sqrt(np.pi)/(kappa*OMEGA)
    # xi
    Rn = np.linalg.norm(R,axis=1); mask = Rn>0
    xi = np.sum([float(erfc(kappa*v))/v for v in Rn[mask]]) + np.sum(c) - 2*kappa/np.sqrt(np.pi) - b
    return jnp.asarray(R),jnp.asarray(G),jnp.asarray(c),float(b),float(xi)

KAPPA = 2.0/L
_R,_G,_C,_B,_XI = _ewald_tables(KAPPA,4,6)

def potential_per_electron(x,R=_R,G=_G,C=_C,B=_B,XI=_XI,kappa=KAPPA):
    r = x.reshape(N,2)
    d = r[:,None,:]-r[None,:,:]; d = d - L*jnp.round(d/L)
    dp = d[IU]                                   # (P,2)
    # real space: sum_R erfc(k|dp+R|)/|dp+R|
    dr = dp[:,None,:]+R[None,:,:]
    rn = jnp.sqrt(jnp.sum(dr**2,-1))
    real = jnp.sum(erfc(kappa*rn)/rn)
    recip = jnp.sum(C[None,:]*jnp.cos(dp@G.T))
    phi_sum = real + recip - B*dp.shape[0]
    return (phi_sum + 0.5*N*XI)/N

_grad = jax.grad(logabs,argnums=1)
def local_energy(theta,x):
    g = _grad(theta,x)
    # Laplacian via jacfwd of grad, trace
    H = jax.jacfwd(_grad,argnums=1)(theta,x)
    lap = jnp.trace(H)
    kin = -0.5*(lap+jnp.sum(g**2))/N
    return kin + potential_per_electron(x), kin

batch_logabs = jax.jit(lambda theta,X: jax.vmap(lambda x: logabs(theta,x))(X))
batch_eloc = jax.jit(lambda theta,X: jax.vmap(lambda x: local_energy(theta,x))(X))
batch_grad_x = jax.jit(lambda theta,X: jax.vmap(lambda x: _grad(theta,x))(X))
batch_dtheta = jax.jit(lambda theta,X: jax.vmap(lambda x: jax.grad(logabs,argnums=0)(theta,x))(X))

# ---- HMC sampler over chains ----
def _hmc_impl(theta,X,key,eps,nstep):
    # X (C,42); target logp = 2*logabs
    C = X.shape[0]
    key,k1,k2 = jax.random.split(key,3)
    P = jax.random.normal(k1,X.shape)
    lp = 2*batch_logabs(theta,X)
    H0 = -lp + 0.5*jnp.sum(P**2,1)
    x = X; p = P
    g = 2*batch_grad_x(theta,x)
    p = p + 0.5*eps*g
    for i in range(nstep):
        x = x + eps*p
        g = 2*batch_grad_x(theta,x)
        if i < nstep-1:
            p = p + eps*g
    p = p + 0.5*eps*g
    lp1 = 2*batch_logabs(theta,x)
    H1 = -lp1 + 0.5*jnp.sum(p**2,1)
    u = jax.random.uniform(k2,(C,))
    acc = u < jnp.exp(jnp.minimum(0.0,H0-H1))
    Xn = jnp.where(acc[:,None],x,X)
    return Xn,key,jnp.mean(acc)
_hmc_jit = jax.jit(_hmc_impl,static_argnums=(4,))
def hmc(theta,X,key,eps,nstep):
    Xn,key,acc = _hmc_jit(theta,X,key,eps,nstep)
    return Xn,key,float(acc)

def sample(theta,nchains=128,burn=200,record=128,thin=2,eps=0.7,nstep=12,seed=1,X0=None,verbose=True):
    key = jax.random.PRNGKey(seed)
    if X0 is None:
        key,k = jax.random.split(key)
        X = jax.random.uniform(k,(nchains,2*N))*L
    else:
        X = jnp.asarray(X0)
    accs=[]; rescued=0
    done=0
    while done<burn:
        step=min(25,burn-done)
        for i in range(step):
            X,key,a = hmc(theta,X,key,eps,nstep); accs.append(a)
        done+=step
        # rescue chains frozen near a node (log|psi| far below median)
        lg=np.array(batch_logabs(theta,X)); med=np.median(lg)
        bad=lg<med-15
        if bad.any():
            rescued+=int(bad.sum())
            key,k=jax.random.split(key)
            X=jnp.asarray(np.where(bad[:,None],np.array(jax.random.uniform(k,X.shape))*L,np.array(X)))
    if verbose: print(f'burn acc {np.mean(accs):.3f} rescued {rescued}',flush=True)
    rec=[]; accs=[]
    for i in range(record*thin):
        X,key,a = hmc(theta,X,key,eps,nstep); accs.append(a)
        if (i+1)%thin==0: rec.append(np.array(X))
    if verbose: print(f'record acc {np.mean(accs):.3f}',flush=True)
    # rec list of (C,42) -> (C,record,42)
    return np.stack(rec,axis=1), np.array(X)

def batch_eloc_fd(theta,X,h=0.02):
    # FD gradient+Laplacian of logabs; X (B,42) small chunk
    B = X.shape[0]; D = X.shape[1]
    eye = jnp.eye(D)
    Xp = X[:,None,:] + h*eye[None,:,:]
    Xm = X[:,None,:] - h*eye[None,:,:]
    fp = batch_logabs(theta,Xp.reshape(B*D,D)).reshape(B,D)
    fm = batch_logabs(theta,Xm.reshape(B*D,D)).reshape(B,D)
    f0 = batch_logabs(theta,X)
    grad = (fp-fm)/(2*h)
    lap = jnp.sum((fp+fm-2*f0[:,None])/h**2,axis=1)
    kin = -0.5*(lap+jnp.sum(grad**2,axis=1))/N
    pot = jax.vmap(lambda x: potential_per_electron(x))(X)
    return kin+pot, kin

def energies(theta,bank,chunk=32,h=0.02):
    # bank (C,R,42) -> E,kin,logabs arrays (C,R)
    C,R,_ = bank.shape
    X = bank.reshape(C*R,2*N)
    Es=[];Ks=[];Ls=[]
    for i in range(0,len(X),chunk):
        xb = jnp.asarray(X[i:i+chunk])
        e,k = batch_eloc_fd(theta,xb,h=h); Es.append(np.array(e)); Ks.append(np.array(k))
        Ls.append(np.array(batch_logabs(theta,xb)))
    return (np.concatenate(Es).reshape(C,R),np.concatenate(Ks).reshape(C,R),
            np.concatenate(Ls).reshape(C,R))

def chain_stats(E):
    # E (C,R) Ha/e -> mean, chain-mean SE, sd, split Rhat-ish
    cm = E.mean(1); C = len(cm)
    mean = cm.mean(); se = cm.std(ddof=1)/np.sqrt(C)
    # split R-hat on chain means halves
    h = E.shape[1]//2
    halves = np.concatenate([E[:,:h].mean(1),E[:,h:2*h].mean(1)])
    # crude: var of half means vs within
    return mean,se,E.std(),cm

def seed_theta():
    z = np.load('params38.npz')
    c3 = z['c3'].reshape(3,6)[:,1:]   # drop m=0 -> (3,5) m=1,2,3,4,6
    theta = np.concatenate([z['u_par'],z['eta_par'],z['p'],c3.ravel()])
    assert len(theta)==35
    return theta,z
