
# Apache-2.0. Frozen projected correction on top of the original pair amplitude.
def _residual(y,coefficients):
    _offset,_cc,_ss,_local,_weights=coefficients
    r=y.reshape(14,3)
    phase=r@jnp.asarray(_waves).T
    co,si=jnp.cos(phase),jnp.sin(phase)
    def pair(v):
        a=v[:7].sum(0);b=v[7:].sum(0)
        return (a+b)**2,(a-b)**2
    pc,ps=pair(co);qc,qs=pair(si)
    h=_offset+(pc+qc)@jnp.asarray(_cc)+(ps+qs)@jnp.asarray(_ss)
    arg=(r[:,None]-r[None,:])*_dk
    r2=2*(1-jnp.cos(arg)).sum(-1)/_dk**2
    grp=np.arange(14)//7
    same=grp[:,None]==grp[None,:]
    for width,coeff in zip((.42,.85,1.6),_local):
        s=width*_rs
        w=jnp.exp(-.5*r2/s**2)
        a=w*(same&~np.eye(14,dtype=bool));b=w*(~same)
        h=h+coeff[0]*a.sum()+coeff[1]*b.sum()
        for off,u in [(2,1.),(5,jnp.sin(arg)/(s*_dk))]:
            m=a[...,None]*u;n=b[...,None]*u
            l=m.sum(1);o=n.sum(1)
            h=h+.5*coeff[off]*((l*l).sum()-(m*m).sum())+coeff[off+1]*(l*o).sum()+.5*coeff[off+2]*((o*o).sum()-(n*n).sum())
    phi=r@jnp.asarray(_ks).T
    real=jnp.cos(phi).reshape(2,7,-1).sum(1)
    imag=jnp.sin(phi).reshape(2,7,-1).sum(1)
    R,G,H,W=np.array(_idx,dtype=int)
    for i in (0,1):
        u,v=real[1-i],imag[1-i]
        x=u[G]*u[H]-v[G]*v[H]-u[W]
        z=v[G]*u[H]+u[G]*v[H]-v[W]
        h=h+(real[i,R]*x-imag[i,R]*z)@jnp.asarray(_weights)
    return 1+h

def build(instance,rule=True):
    if instance["instance_id"]!=_instance:raise ValueError("wrong frozen cell")
    parent=_parent_build(instance,rule=rule)
    def forward(params,x):
        coeff=tuple(params["residual_"+key] for key in ("offset","cc","ss","local","weights"))
        sign,ln=parent({k:v for k,v in params.items() if not k.startswith("residual_")},x)
        f=jax.vmap(lambda y:_residual(y,coeff))(x)
        return sign*jnp.sign(f),ln+jnp.log(jnp.abs(f))
    return forward
