# Own transcription of PR #38 entrant equations (state text read via API) for paired comparison.
import numpy as np, jax, jax.numpy as jnp
import model as M
jax.config.update('jax_enable_x64',True)
N,RS,L,LC=M.N,M.RS,M.L,M.LC
OFF=M.OFF; IU=M.IU; KH=M.KH; GSH=M.GSH
_z=np.load('params38.npz')
P={k:jnp.asarray(_z[k]) for k in _z.files}
def _sat(m,wrs):
    u=2.0/wrs; return 3.0*np.exp(-0.5*u*u)*(u**m)
def _feats(d,r2):
    cut=jnp.where(OFF&(r2<LC**2),(1-r2/LC**2)**3,0.0); z=d[...,0]+1j*d[...,1]
    blind=[];gs=[];Zs={};Zt={}
    for iw,w_rs in enumerate((1.2,2.0,3.0)):
        w=w_rs*RS; g=jnp.exp(-r2/(2*w*w))*cut; gs.append(g); zw=z/w
        pw={0:jnp.ones_like(zw)}; p=jnp.ones_like(zw)
        for m in range(1,7): p=p*zw; pw[m]=p
        for m in (0,1,2,3,4,6):
            t=g*pw[m]; Zi=jnp.sum(t,1)
            blind.append(-(jnp.sum(Zi.real**2+Zi.imag**2)-jnp.sum(t.real**2+t.imag**2))/N)
            if m>=1:
                Zs[(iw,m)]=Zi; Zt[(iw,m)]=Zi/jnp.sqrt(_sat(m,w_rs)**2+(Zi.real**2+Zi.imag**2))
    out=[]; WS=(1.2,2.0,3.0)
    for i1,i2 in ((0,1),(0,2),(1,2)):
        g12=gs[i1]*gs[i2]; r2s=r2/(WS[i1]*RS*WS[i2]*RS); p2=jnp.ones_like(r2s); pm={}
        for m in range(1,7):
            p2=p2*r2s
            if m in (1,2,3,4,6): pm[m]=p2
        for m in (1,2,3,4,6):
            cross=jnp.sum(jnp.real(Zs[(i1,m)]*jnp.conj(Zs[(i2,m)])))
            out.append(-(cross-jnp.sum(g12*pm[m]))/(N*_sat(m,WS[i1])*_sat(m,WS[i2])))
    for iw in range(3):
        for m1,m2 in ((1,1),(1,2),(2,2),(2,4),(3,3)):
            out.append(-jnp.sum(jnp.real(Zt[(iw,m1)]*Zt[(iw,m2)]*jnp.conj(Zt[(iw,m1+m2)])))/N)
    for iw in range(3):
        for m in (1,2,3,4,6):
            a=Zt[(iw,m)]; out.append(-jnp.sum((a.real**2+a.imag**2)**2)/N)
    return jnp.stack(blind),jnp.stack(out)
def _angular(x):
    Ls=np.sqrt(np.pi*N); r=(x/RS).reshape(N,2)
    d=r[:,None,:]-r[None,:,:]; d=d-Ls*jnp.round(d/Ls); u=d/3.0; t=jnp.sum(u**2,-1)
    s=jnp.ones((N,N))
    mask=OFF&(t<1.0); h0=jnp.where(mask,(1-t)**3,0.0); hs=[h0]
    for k in range(4): hs.append(hs[-1]*(t-0.42))
    pair=[]
    for k in range(5): pair.append(jnp.sum(hs[k][IU]))
    for k in range(5): pair.append(jnp.sum((s*hs[k])[IU]))
    W=jnp.stack([hs[0],hs[1],s*hs[0],s*hs[1]],-1)
    b=jnp.einsum('ijk,ijd->ikd',W,u); c=jnp.einsum('ijk,ijd,ije->ikde',W,u,u)
    out=list(pair)
    for l in (1,2):
        for k in range(4):
            for m in range(k+1):
                if l==1:
                    G=b[:,m][:,None,:]-W[:,:,m][...,None]*u; V=jnp.sum(u*G,axis=-1)
                else:
                    C=jnp.einsum('ide,ije->ijd',c[:,m],u); c0=jnp.trace(c[:,m],axis1=1,axis2=2)
                    G=2*(C-c0[:,None,None]*u/2-W[:,:,m][...,None]*u*t[...,None]*0.5)
                    V=jnp.sum(u*G,axis=-1)/2
                out.append(jnp.sum(W[:,:,k]*V))
    return jnp.stack(out)
def _gate(v,s=2.0):
    z=v/s; u=z/jnp.hypot(1.0,z)
    return s*(jnp.log(z+jnp.sqrt(z*z+1.0))+u**3/6.0+0.175*u**5)
def logabs(x):
    r=x.reshape(N,2); d=r[:,None,:]-r[None,:,:]; d=d-L*jnp.round(d/L); r2=jnp.sum(d**2,-1)
    dist=jnp.sqrt(jnp.where(OFF,r2,1.0))
    J=jnp.sum(M._poly(dist,M._ucoeff(P['u_par'],1/3))[IU]); dp=d[IU]
    for si,g in enumerate(GSH): J=J+P['p'][si]*jnp.sum(jnp.cos(dp@g.T))
    eta=jnp.where(OFF,M._poly(dist,P['eta_par']),0.0)
    y=r+jnp.sum(eta[...,None]*d,axis=1)
    ph=y@KH.T; A=jnp.concatenate([jnp.ones((N,1)),jnp.cos(ph),jnp.sin(ph)],1)
    s,l=jnp.linalg.slogdet(A); la=J+l
    c3f,extf=_feats(d,r2)
    la=la+P['c3']@c3f+P['cext']@extf
    la=la+_gate((_angular(x)-P['ang_center'])@P['ang'])
    return la
batch_logabs=jax.jit(lambda X: jax.vmap(logabs)(X))
_grad=jax.grad(logabs)
batch_grad=jax.jit(lambda X: jax.vmap(_grad)(X))
def batch_eloc_fd(X,h=0.02):
    B,D=X.shape; eye=jnp.eye(D)
    Xp=X[:,None,:]+h*eye[None]; Xm=X[:,None,:]-h*eye[None]
    fp=batch_logabs(Xp.reshape(B*D,D)).reshape(B,D)
    fm=batch_logabs(Xm.reshape(B*D,D)).reshape(B,D)
    f0=batch_logabs(X)
    grad=(fp-fm)/(2*h); lap=jnp.sum((fp+fm-2*f0[:,None])/h**2,axis=1)
    kin=-0.5*(lap+jnp.sum(grad**2,axis=1))/N
    pot=jax.vmap(lambda x: M.potential_per_electron(x))(X)
    return kin+pot,kin
def energies(bank,chunk=16):
    C,R,_=bank.shape; X=bank.reshape(-1,42); Es=[];Ks=[];Ls=[]
    for i in range(0,len(X),chunk):
        e,k=batch_eloc_fd(X[i:i+chunk]); Es.append(np.array(e)); Ks.append(np.array(k))
        Ls.append(np.array(batch_logabs(X[i:i+chunk])))
    return np.concatenate(Es).reshape(C,R),np.concatenate(Ks).reshape(C,R),np.concatenate(Ls).reshape(C,R)
def _hmc_impl(X,key,eps,nstep):
    C=X.shape[0]; key,k1,k2=jax.random.split(key,3)
    P0=jax.random.normal(k1,X.shape); lp=2*batch_logabs(X); H0=-lp+0.5*jnp.sum(P0**2,1)
    x=X; p=P0; g=2*batch_grad(x); p=p+0.5*eps*g
    for i in range(nstep):
        x=x+eps*p; g=2*batch_grad(x)
        if i<nstep-1: p=p+eps*g
    p=p+0.5*eps*g; lp1=2*batch_logabs(x); H1=-lp1+0.5*jnp.sum(p**2,1)
    acc=jax.random.uniform(k2,(C,))<jnp.exp(jnp.minimum(0.0,H0-H1))
    return jnp.where(acc[:,None],x,X),key,jnp.mean(acc)
_hmc=jax.jit(_hmc_impl,static_argnums=(3,))
def sample(nchains=96,burn=100,record=48,eps=1.6,nstep=8,seed=201,X0=None):
    key=jax.random.PRNGKey(seed)
    if X0 is None:
        key,k=jax.random.split(key); X=jax.random.uniform(k,(nchains,42))*L
    else: X=jnp.asarray(X0)
    accs=[]; rescued=0; done=0
    while done<burn:
        step=min(25,burn-done)
        for i in range(step):
            X,key,a=_hmc(X,key,eps,nstep); accs.append(float(a))
        done+=step
        lg=np.array(batch_logabs(X)); bad=lg<np.median(lg)-15
        if bad.any():
            rescued+=int(bad.sum()); key,k=jax.random.split(key)
            X=jnp.asarray(np.where(bad[:,None],np.array(jax.random.uniform(k,X.shape))*L,np.array(X)))
    print(f'entrant burn acc {np.mean(accs):.3f} rescued {rescued}',flush=True)
    rec=[]; accs=[]
    for i in range(record):
        X,key,a=_hmc(X,key,eps,nstep); accs.append(float(a)); rec.append(np.array(X))
    print(f'entrant record acc {np.mean(accs):.3f}',flush=True)
    return np.stack(rec,axis=1),np.array(X)
