"""Standalone JAX state for HEG3D/sc_19_P_19_0_100 (Muse Spark 1.3 / Muse).
33-parameter Slater-Jastrow-backflow: closed-shell plane-wave determinant
(|n|^2<=2) with orbital dressing, pair Jastrow (long-range polynomial with
zero slope at origin plus short-range cusp term -A*exp(-r/(4A)), like-spin
cusp slope +1/4), backflow polynomial, Fourier pair shells |m|^2=1..6,
capped three-body crowding 0.5*tanh(w_i/0.5) with smooth periodic kernels
exp(-a*q), a in {2,5,12,30,75}. theta[31:33] are unused (zero site mixing).
build(instance)->apply_fn(params,x)->(sign,logabs); x (batch,19,3) bohr.
Apache-2.0.
"""
import numpy as np, jax, jax.numpy as jnp
N=19
def _shells(max2):
    ms=np.array([(a,b,c) for a in range(-3,4) for b in range(-3,4) for c in range(-3,4)
                 if not (a==b==c==0)],float)
    g2=np.sum(ms**2,1); out=[]
    for v in sorted(set(g2)):
        if v<=max2: out.append(ms[g2==v])
    return out
def init_params(instance):
    return {"theta":np.zeros(33)}
def build(instance):
    p=instance["params"]; rs=float(p["rs"])
    assert (int(p["N_up"]),int(p["N_dn"]))==(19,0)
    L=rs*(4*np.pi*N/3)**(1/3); Lc=L/2
    korb=np.array([(a,b,c) for a in(-1,0,1) for b in(-1,0,1) for c in(-1,0,1)
                   if a*a+b*b+c*c<=2],float)*2*np.pi/L
    gsh=_shells(6); G=np.concatenate(gsh)*2*np.pi/L
    gidx=np.concatenate([np.full(len(g),i) for i,g in enumerate(gsh)])
    dsh=_shells(3); DG=np.concatenate(dsh)*2*np.pi/L
    didx=np.concatenate([np.full(len(g),i) for i,g in enumerate(dsh)])
    iu=np.triu_indices(N,1); asc=np.array([2.,5.,12.,30.,75.])
    korb_j,G_j,DG_j=jnp.asarray(korb),jnp.asarray(G),jnp.asarray(DG)
    gidx_j,didx_j=jnp.asarray(gidx),jnp.asarray(didx)
    asc_j=jnp.asarray(asc); off=jnp.asarray(1-np.eye(N))
    def single(params,x):
        th=params["theta"] if isinstance(params,dict) else params
        uc,eta_c,pc,c3,dress=th[:8],th[8:16],th[16:22],th[22:27],th[27:30]
        d=x[:,None,:]-x[None,:,:]; d=d-L*jnp.round(d/L)
        dist=jnp.sqrt(jnp.sum(d**2,-1)+1e-30); t=dist/Lc
        ufull=jnp.concatenate([uc[:1],(3*uc[0])[None],uc[1:]])
        tp=jnp.stack([t**l for l in range(9)],-1)
        A=jnp.abs(th[30])+0.2
        u=jnp.where(t<1,(t-1)**3*jnp.sum(tp*ufull,-1),0.0)-A*jnp.exp(-dist/(4*A))
        la=jnp.sum(u[iu])
        eta=jnp.where(t<1,(t-1)**3*jnp.sum(tp[...,:8]*eta_c,-1),0.0)*off
        y=x+jnp.sum(eta[...,None]*d,axis=1)
        ph=x@G_j.T
        rho2=jnp.sum(jnp.cos(ph),0)**2+jnp.sum(jnp.sin(ph),0)**2
        la=la+0.5*jnp.sum(pc[gidx_j]*rho2)-0.5*N*jnp.sum(pc[gidx_j])
        q=jnp.sum((1-jnp.cos(2*np.pi*d/L))/2,axis=-1)
        S=jnp.sum(jnp.exp(-q[:,:,None]*asc_j[None,None,:])*off[...,None],axis=1)
        la=la+jnp.sum(0.5*jnp.tanh(jnp.sum(S*c3[None,:],axis=1)/0.5))
        dressfac=1.0+jnp.sum(dress[didx_j][None,:]*jnp.cos(y@DG_j.T),axis=1)
        M=jnp.exp(1j*(y@korb_j.T))*dressfac[:,None]
        sign,logabs=jnp.linalg.slogdet(M)
        return sign,la+logabs
    def apply_fn(params,x):
        return jax.vmap(lambda xi:single(params,xi))(x)
    return apply_fn
