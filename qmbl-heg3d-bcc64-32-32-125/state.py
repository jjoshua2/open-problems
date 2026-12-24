"""Standalone JAX state for HEG3D bcc_64_P_32_32_125 (Muse Spark 1.3 / Muse).
SJB AFM bcc crystal + extensions: p shells 10, w shells 8, capped crowding
0.5*tanh(w_i/0.5), site-Gaussian, 3-Gaussian orbitals, capped site-collective
(spin-resolved), Lc scale. build(instance)->apply_fn(params,x)->(sign,logabs).
Params: dict with theta (84,) array (checkpoint params.npz).
Apache-2.0.
"""
import numpy as np, jax, jax.numpy as jnp
UNIT=np.array([[-.5,.5,.5],[.5,-.5,.5],[.5,.5,-.5]],float)
SHIFTS_M=np.array([(a,b,c) for a in(-1,0,1)for b in(-1,0,1)for c in(-1,0,1)],float)
def _shells(B,n,scale=1.0):
    m=np.array([(a,b,c)for a in range(-6,7)for b in range(-6,7)for c in range(-6,7)])
    G=(m@B)*scale;g2=np.sum(G**2,1);pos=np.array([tuple(v)>(0,0,0)for v in m])
    G,g2=G[pos],g2[pos];o=np.argsort(g2);G,g2=G[o],g2[o];out=[];i=0
    while i<len(g2)and len(out)<n:
        j=i+1
        while j<len(g2)and abs(g2[j]-g2[i])<=1e-6*max(1,g2[i]):j+=1
        out.append(G[i:j]);i=j
    return out
def init_params(instance):
    return {"theta":np.zeros(84)}
def build(instance):
    p=instance["params"];rs=float(p["rs"]);n_up=int(p["N_up"]);n_dn=int(p["N_dn"])
    assert (n_up,n_dn)==(32,32)
    om=64*4*np.pi/3*rs**3;s=(om/abs(np.linalg.det(UNIT)))**(1/3);A=UNIT*s
    B=2*np.pi*np.linalg.inv(A).T;Ainv=np.linalg.inv(A);Lc=0.99*s*np.sqrt(3)/4
    shifts=SHIFTS_M@A
    up,dn=[],[]
    for i in range(4):
     for j in range(4):
      for k in range(4):
        pos=(i*A[0]+j*A[1]+k*A[2])/4;(up if (i+j+k)%2==0 else dn).append(pos)
    sites=[jnp.asarray(np.array(up)),jnp.asarray(np.array(dn))]
    allsites=jnp.asarray(np.concatenate([np.array(up),np.array(dn)]))
    gs=_shells(B,10);ks=_shells(B,8,4.0)
    G=jnp.asarray(np.concatenate(gs));Gsh=np.concatenate([np.full(len(g),i)for i,g in enumerate(gs)])
    K=jnp.asarray(np.concatenate(ks));Ksh=np.concatenate([np.full(len(g),i)for i,g in enumerate(ks)])
    spin=np.array([0]*32+[1]*32);same_np=spin[:,None]==spin[None,:]
    iu=np.triu_indices(64,1);same_p=same_np[iu];off=jnp.asarray(~np.eye(64,dtype=bool));same=jnp.asarray(same_np)
    A_j=jnp.asarray(A);Ainv_j=jnp.asarray(Ainv);shifts_j=jnp.asarray(shifts)
    def poly(t,cc):
        pw=t[...,None]**jnp.arange(cc.shape[-1])
        return jnp.where(t<1.,((t-1.)**3)*jnp.sum(cc*pw,-1),0.)
    def single(params,x):
        th=params["theta"] if isinstance(params,dict) else params
        r=x.reshape(64,3);draw=r[:,None,:]-r[None,:,:];f=draw@Ainv_j;d0=draw-jnp.round(f)@A_j
        cand=jax.lax.stop_gradient(d0)[...,None,:]+shifts_j
        idx=jnp.argmin(jnp.sum(cand**2,-1),axis=-1);d=d0+shifts_j[idx]
        dist=jnp.sqrt(jnp.where(off,jnp.sum(d**2,-1),1.))
        Lc_eff=Lc*(1+0.1*jnp.tanh(th[80]));t=dist/Lc_eff
        def ufull(free,gam):return jnp.concatenate([free[:1],(3*free[0]-gam*Lc_eff)[None],free[1:]])
        u=jnp.where(same,poly(t,ufull(th[1:9],.25)),poly(t,ufull(th[9:17],.5)))
        J=jnp.sum(u[iu]);dp=draw[iu];cosG=jnp.cos(dp@G.T)
        pw=jnp.where(same_p[:,None],th[33:43][Gsh][None,:],th[43:53][Gsh][None,:])
        J=J+jnp.sum(pw*cosG)+jnp.sum(th[53:61][Ksh][None,:]*jnp.cos(r@K.T))
        eta=jnp.where(same,poly(t,th[17:25]),poly(t,th[25:33]));eta=jnp.where(off,eta,0.)
        y=r+jnp.sum(eta[...,None]*d,axis=1)
        # crowding + site + collective
        cr=th[61:70];h=jnp.where(same,poly(t,cr[:4]),poly(t,cr[4:8]));h=jnp.where(off,h,0.)
        wi=cr[8]+jnp.sum(h,axis=1);J=J+jnp.sum(0.5*jnp.tanh(wi/0.5))
        dd=r[:,None,:]-allsites[None,:,:];ff=dd@Ainv_j;dd0=dd-jnp.round(ff)@A_j
        disp=dd0[:,:,None,:]+shifts_j[None,None,:,:];d2=jnp.sum(disp**2,-1)
        beta=jnp.exp(th[71])/rs**2;J=J+th[70]*jnp.sum(jnp.exp(-beta*d2))
        coll=th[76:80];beta2=jnp.exp(coll[2])/rs**2;exs=jnp.exp(-beta2*d2)
        sI=jnp.sum(exs,axis=(0,2));sI_up=jnp.sum(exs[:32],axis=(0,2));sI_dn=jnp.sum(exs[32:],axis=(0,2))
        J=J+jnp.sum(0.5*jnp.tanh((coll[0]*sI+th[81]*sI_up+th[82]*sI_dn+coll[1])/0.5))
        alpha=jnp.exp(th[0]);orb=th[72:76];a2=alpha*jnp.exp(orb[0]);a3=alpha*jnp.exp(orb[2])
        la=J;sign=jnp.ones(())
        for ys,st in ((y[:32],sites[0]),(y[32:],sites[1])):
            ddy=ys[:,None,:]-st[None,:,:];fy=ddy@Ainv_j;dd0y=ddy-jnp.round(fy)@A_j
            dispy=dd0y[:,:,None,:]+shifts_j[None,None,:,:];r2=jnp.sum(dispy**2,-1)
            mat=jnp.sum(jnp.exp(-alpha*r2)+orb[1]*jnp.exp(-a2*r2)+orb[3]*jnp.exp(-a3*r2),axis=-1)
            sg,ld=jnp.linalg.slogdet(mat);sign=sign*sg;la=la+ld
        return sign,la
    def apply_fn(params,x):
        return jax.vmap(lambda xi:single(params,xi))(x)
    return apply_fn
