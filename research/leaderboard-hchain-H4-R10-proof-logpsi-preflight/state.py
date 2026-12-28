"""H4/R10 proof-derived full dispersion state; fixed, no fit. Apache-2.0."""
import itertools
import jax
import jax.numpy as jnp

VERSION = "h4-r10-full-dispersion-v1"
A, B = 0.41, 1.6
R = 10.0
N = 4
UP, DN = (0, 2), (1, 3)

def terms(a=A, b=B):
    out = [(1.0, (0, 0, 0, 0))]
    for i,j in itertools.combinations(range(4), 2):
        d=(j-i)*R
        for k in range(3):
            for c,ki,kj in ((-a*(1,1,-2)[k]/d**3,1+k,1+k),
                            ( b*(1,1,-1)[k]/d**4,1+k,4+k),
                            (-b*(1,1,-1)[k]/d**4,4+k,1+k)):
                labels=[0]*4
                labels[i],labels[j]=ki,kj
                out.append((c,tuple(labels)))
    return out

def build(instance):
    n=int(instance["n_sites"]); p=instance["params"]
    assert instance.get('model','Hchain')=='Hchain' and instance.get('boundary','O')=='O' and p.get('basis','none')=='none'
    assert (n,int(p.get("N_up",2)),int(p.get("N_dn",2)),float(p["R"]))==(4,2,2,10.)
    sites=jnp.zeros((4,3),dtype=jnp.float64).at[:,2].set(jnp.arange(4,dtype=jnp.float64)*R)
    tab=terms()
    co=jnp.asarray([t[0] for t in tab],dtype=jnp.float64)
    lab=jnp.asarray([t[1] for t in tab],dtype=jnp.int32)
    # params is unused: the state is fixed by the proof. No optimizer state
    # or tunable coefficients enter this candidate.
    def one(params, xi):
        d=xi.reshape(4,3)[:,None,:]-sites[None,:,:]
        r=jnp.sqrt(jnp.sum(d*d,axis=-1))
        # Det row scaling is exactly compensated in logabs. For each row the
        # same-spin two centers differ by at most 20 bohr; no orbital underflow
        # occurs even at huge distances. Stop-gradient does not alter physical
        # derivatives: the arbitrary common scale cancels algebraically.
        m=jax.lax.stop_gradient(jnp.stack([jnp.min(r[0,jnp.array(UP)]),jnp.min(r[1,jnp.array(UP)]),
                                          jnp.min(r[2,jnp.array(DN)]),jnp.min(r[3,jnp.array(DN)])]))
        # Evaluate only same-spin orbitals (avoid exponentiating unused
        # opposite-spin columns at extreme distances).
        rs=jnp.stack([r[0,jnp.array(UP)],r[1,jnp.array(UP)],r[2,jnp.array(DN)],r[3,jnp.array(DN)]])
        ds=jnp.stack([d[0,jnp.array(UP)],d[1,jnp.array(UP)],d[2,jnp.array(DN)],d[3,jnp.array(DN)]])
        x,y,z=ds[...,0],ds[...,1],ds[...,2]
        f=jnp.stack([jnp.ones_like(rs), x*(1+rs/4),y*(1+rs/4),z*(1+rs/4),x*z,y*z,z*z-(x*x+y*y)/2],axis=-1)
        t=jnp.exp(m[:,None]-rs)[...,None]*f
        # 2x2 determinant per spin, polynomial expanded as 55 configurations.
        # Do not divide by the baseline determinant (the full nodal surface
        # can differ from the baseline). No positive floor or node clipping.
        u=t[0,0,lab[:,0]]*t[1,1,lab[:,2]]-t[1,0,lab[:,0]]*t[0,1,lab[:,2]]
        v=t[2,0,lab[:,1]]*t[3,1,lab[:,3]]-t[3,0,lab[:,1]]*t[2,1,lab[:,3]]
        psi=jnp.sum(co*u*v)
        return jnp.log(jnp.abs(psi))-jnp.sum(m)+jnp.where(psi<0,1j*jnp.pi,0.0)

    def apply_fn(params,x):
        return jax.vmap(lambda xi: one(params,xi))(x.astype(jnp.float64))
    return apply_fn
