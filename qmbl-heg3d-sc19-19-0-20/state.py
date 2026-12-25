"""Standalone JAX state for HEG3D/sc_19_P_19_0_20 (Muse Spark 1.3 / Muse).
30-parameter Slater-Jastrow-backflow: plane-wave determinant (closed shell
|n|^2=0,1,2: 1+6+12=19) with real orbital dressing, pair Jastrow polynomial with
like-spin cusp 1/4, backflow polynomial, Fourier pair shells |m|^2=1..6,
capped three-body crowding 0.5*tanh(w_i/0.5) at five widths.
build(instance)->apply_fn(params,x)->(sign,logabs); x shape (batch,19,3) bohr,
cubic box L=rs*(4*pi*19/3)^(1/3). Params: dict theta (30,) (params.npz).
Apache-2.0.
"""
import numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64",True)
N=19
def _shells(max2):
    ms=np.array([(a,b,c) for a in range(-3,4) for b in range(-3,4) for c in range(-3,4)
                 if not (a==b==c==0)],float)
    g2=np.sum(ms**2,1); out=[]
    for v in sorted(set(g2)):
        if v<=max2: out.append(ms[g2==v])
    return out
def init_params(instance):
    return {"theta":np.zeros(30)}
def build(instance):
    p=instance["params"]; rs=float(p["rs"])
    assert (int(p["N_up"]),int(p["N_dn"]))==(19,0)
    L=rs*(4*np.pi*N/3)**(1/3); Lc=L/2
    korb=np.array([(a,b,c) for a in range(-2,3) for b in range(-2,3) for c in range(-2,3) if a*a+b*b+c*c<=2],float)*2*np.pi/L
    assert len(korb)==N
    gsh=_shells(6); G=np.concatenate(gsh)*2*np.pi/L
    gidx=np.concatenate([np.full(len(g),i) for i,g in enumerate(gsh)])
    dsh=_shells(3); DG=np.concatenate(dsh)*2*np.pi/L
    didx=np.concatenate([np.full(len(g),i) for i,g in enumerate(dsh)])
    iu=np.triu_indices(N,1); widths=np.array([0.5,0.8,1.2,1.8,2.7])*rs
    korb_j,G_j,DG_j=jnp.asarray(korb),jnp.asarray(G),jnp.asarray(DG)
    gidx_j,didx_j=jnp.asarray(gidx),jnp.asarray(didx)
    widths_j=jnp.asarray(widths); off=jnp.asarray(1-np.eye(N))
    def single(params,x):
        th=params["theta"] if isinstance(params,dict) else params
        uc,eta_c,pc,c3,dress=th[:8],th[8:16],th[16:22],th[22:27],th[27:30]
        d=x[:,None,:]-x[None,:,:]; d=d-L*jnp.round(d/L)
        dist=jnp.sqrt(jnp.sum(d**2,-1)+1e-30); t=dist/Lc
        ufull=jnp.concatenate([uc[:1],(3*uc[0]-0.25*Lc)[None],uc[1:]])
        tp=jnp.stack([t**l for l in range(9)],-1)
        u=jnp.where(t<1,(t-1)**3*jnp.sum(tp*ufull,-1),0.0)
        la=jnp.sum(u[iu])
        eta=jnp.where(t<1,(t-1)**3*jnp.sum(tp[...,:8]*eta_c,-1),0.0)*off
        y=x+jnp.sum(eta[...,None]*d,axis=1)
        ph=x@G_j.T
        rho2=jnp.sum(jnp.cos(ph),0)**2+jnp.sum(jnp.sin(ph),0)**2
        la=la+0.5*jnp.sum(pc[gidx_j]*rho2)-0.5*N*jnp.sum(pc[gidx_j])
        S=jnp.sum(jnp.exp(-(dist[:,:,None]/widths_j[None,None,:])**2)*off[...,None],axis=1)
        la=la+jnp.sum(0.5*jnp.tanh(jnp.sum(S*c3[None,:],axis=1)/0.5))
        dressfac=1.0+jnp.sum(dress[didx_j][None,:]*jnp.cos(y@DG_j.T),axis=1)
        M=jnp.exp(1j*(y@korb_j.T))*dressfac[:,None]
        sign,logabs=jnp.linalg.slogdet(M)
        return sign,la+logabs
    def apply_fn(params,x):
        return jax.vmap(lambda xi:single(params,xi))(x)
    return apply_fn
