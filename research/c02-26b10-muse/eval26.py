"""Own evaluator (Muse) for #45 26e rs10 periodic-fields state.
Math per parent state spec (patunz SJB + angular + bounded periodic field,
Apache-2.0). theta = [coeff(22), angular(63)]; base(41) frozen."""
import numpy as np, jax, jax.numpy as jnp
from itertools import product
from scipy.special import erfc
jax.config.update('jax_enable_x64', True)
N, NUP, RS = 26, 13, 10.0
Lphys = np.sqrt(np.pi*N)*RS
Ls = np.sqrt(np.pi*N)          # scaled length
ks = 2*np.pi/Ls
d = np.load('/home/hatch/workspace/qmbl-c02-26b10/params.npz')
BASE = d['base']; TH0 = np.concatenate([d['coeff'], d['angular'].ravel()])
spin = np.arange(N) < NUP
SAME = jnp.asarray(spin[:,None]==spin[None,:])
MASK = jnp.asarray(~np.eye(N,dtype=bool))
half = sorted([p for p in product(range(-7,8),repeat=2) if p>(0,0)], key=lambda p:p[0]**2+p[1]**2)
idx = np.asarray(half,float); mvals = (idx**2).sum(1)
SHELLS = [jnp.asarray(ks*idx[mvals==l].T) for l in np.unique(mvals)[:8]]
KUP = jnp.asarray(ks*idx[:NUP//2].T); KDN = jnp.asarray(ks*idx[:(N-NUP)//2].T)
B = jnp.asarray(BASE)

def angular_term(ang, delta):
    rad2 = (delta**2).sum(-1)
    cutoff = jnp.maximum(1.0-4.0*rad2/Ls**2,0.0)**3
    xy = delta[:,:,0]+1j*delta[:,:,1]
    ans = 0.0
    for j,w in enumerate((1.2,2.0,3.0)):
        g = cutoff*jnp.exp(-rad2/(2*w*w))
        for l in range(1,7):
            z = g*(xy**l)
            a,b_ = z*SAME, z*(~SAME)
            p,q = a.sum(1), b_.sum(1)
            u,v,t = ang[j,l]
            dot = lambda A,B_: jnp.real(A*jnp.conj(B_)).sum()
            ans = ans + 0.5*u*(dot(p,p)-dot(a,a)) + v*dot(p,q) + 0.5*t*(dot(q,q)-dot(b_,b_))
    return ans

def logabs_single(th, x):
    c = th[:22]; ang = th[22:].reshape(3,7,3)
    pos = x.reshape(N,2)/RS
    dx = pos[:,None,:]-pos[None,:,:]
    dd = dx - Ls*jnp.round(dx/Ls)
    radius = jnp.sqrt(jnp.where(MASK,(dd*dd).sum(2),1.0))*RS
    rc = B[40]
    cut = (jnp.minimum(radius-rc,0.0)**3)*MASK
    def poly(off,gamma):
        a = B[off:off+8]
        if gamma:
            a1 = (3.0*a[0]*rc**2-gamma)/rc**3
            a = jnp.concatenate([a[:1],a1.reshape(1),a[1:]])
        v = 0.0
        for z in a[::-1]: v = v*radius+z
        return cut*v
    eta = jnp.where(SAME, poly(16,0.0), poly(24,0.0))
    moved = pos + (eta[:,:,None]*dd).sum(1)
    J = 0.5*jnp.where(SAME, poly(0,1/3), poly(8,1.0)).sum()
    for j,kmat in enumerate(SHELLS):
        ph = pos@kmat
        J = J + B[32+j]*((jnp.cos(ph).sum(0)**2+jnp.sin(ph).sum(0)**2-N).sum())
    for group,kmat in ((moved[:NUP],KUP),(moved[NUP:],KDN)):
        ph = group@kmat
        _,ld = jnp.linalg.slogdet(jnp.concatenate([jnp.ones((len(group),1)),jnp.cos(ph),jnp.sin(ph)],1))
        J = J+ld
    t = (1.0-jnp.cos(ks*dx)).sum(-1)/ks**2
    s = jnp.sin(ks*dx)/ks
    terms=[]
    for w in (0.48,0.68,0.95,1.35):
        g = jnp.exp(-t/w**2)*MASK
        terms.extend([0.5*(g*sel).sum() for sel in (SAME,~SAME)])
        p_ch,q_ch = [s*(g*sel)[:,:,None] for sel in (SAME,~SAME)]
        terms.extend([(p_ch.sum(1)**2).sum()-(p_ch**2).sum(),
                      (q_ch.sum(1)**2).sum()-(q_ch**2).sum(),
                      2.0*(p_ch.sum(1)*q_ch.sum(1)).sum()])
    terms.append(angular_term(ang,dd))
    arg = c[:-1]@jnp.stack(terms)+c[-1]
    return J + arg/((1.0+(arg/1.5)**6)**(1/6))

logabs_batch = jax.jit(jax.vmap(logabs_single,in_axes=(None,0)))

# Ewald potential (standard setup, same as prior Muse lanes)
def _ewald_setup():
    L=Lphys; omega=L*L; kappa=4.0/L
    mm=np.array([(a,b) for a in range(-2,3) for b in range(-2,3)],float); images=mm*L
    g_max=2*kappa*6.1; mmax=int(np.ceil(g_max*L/(2*np.pi)))+1
    m=np.array([(a,b) for a in range(-mmax,mmax+1) for b in range(-mmax,mmax+1)],float)
    G=m*(2*np.pi/L); gg=np.linalg.norm(G,axis=1); keep=(gg>0)&(gg<=g_max)
    nz=m!=0; first=np.where(nz.any(1),m[np.arange(len(m)),nz.argmax(1)],0); keep&=first>0
    G,gg=G[keep],gg[keep]; c_ew=(2*np.pi/omega)*erfc(gg/(2*kappa))/gg
    bg=2*np.sqrt(np.pi)/(kappa*omega); R=np.linalg.norm(images,axis=1); R=R[R>0]
    xi=float(np.sum(erfc(kappa*R)/R)+2*np.sum(c_ew)-2*kappa/np.sqrt(np.pi)-bg)
    wG=2*c_ew; const=-0.5*N*(N-1)*bg+0.5*N*xi-0.5*N*np.sum(wG)
    return images,G,wG,kappa,const
_images,_G,_wG,_kappa,_const=_ewald_setup()
IU=np.triu_indices(N,1)
def ewald(Xb):
    from jax.scipy.special import erfc as jerfc
    images,G,wG=jnp.asarray(_images),jnp.asarray(_G),jnp.asarray(_wG)
    def ew(X):
        r=X.reshape(-1,N,2); dd=r[:,:,None,:]-r[:,None,:,:]
        dd=dd[:,IU[0],IU[1]]; dd=dd-Lphys*jnp.round(dd/Lphys)
        dist=jnp.linalg.norm(dd[:,:,None,:]+images[None,None],axis=-1)
        e=jnp.sum(jerfc(_kappa*dist)/dist,axis=(1,2))
        ph=r@G.T; rho2=jnp.sum(jnp.cos(ph),1)**2+jnp.sum(jnp.sin(ph),1)**2
        return e+0.5*rho2@wG+_const
    return np.array(jax.jit(ew)(jnp.asarray(Xb)))

def eloc_O(th,X,h=0.01):
    """E (Ha total), O=dlogabs/dth, logabs. FD kinetic (h=0.01 bohr),
    autodiff O. FD validated in prior Muse lanes (~1e-4 uHa/e mean)."""
    thj=jnp.asarray(th); dim=X.shape[1]
    la=np.array(logabs_batch(thj,jnp.asarray(X)))
    # FD grad+lap: batched perturbed configs
    kin=np.zeros(len(X))
    for i in range(0,len(X),48):
        Xb=X[i:i+48]; rows=[]
        for sgn in (1,-1):
            P=np.repeat(Xb,dim,axis=0)
            P[np.arange(len(P)),np.tile(np.arange(dim),len(Xb))]+=sgn*h
            rows.append(np.array(logabs_batch(thj,jnp.asarray(P))).reshape(len(Xb),dim))
        lp,lm=rows
        g=(lp-lm)/(2*h); lap=((lp+lm-2*la[i:i+48,None])/h**2).sum(1)
        kin[i:i+48]=-0.5*(lap+(g*g).sum(1))
    of=jax.jit(jax.vmap(lambda x: jax.grad(lambda tt: logabs_single(tt,x))(thj)))
    Os=[]
    for i in range(0,len(X),64):
        Os.append(np.array(of(jnp.asarray(X[i:i+64]))))
    return kin+ewald(X),np.concatenate(Os),la
