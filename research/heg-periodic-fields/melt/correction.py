"""Add to log |psi|. Caller supplies rs-scaled positions (N,2), up spins first.
Use jax.numpy or numpy as xp. The fit is specific to the capped 74/30 research model.
"""
def correction(xp,x,up,L,coeff,mu):
    n=x.shape[0]
    d=x[:,None,:]-x[None,:,:]
    d=d-L*xp.round(d/L)
    r2=xp.sum(d*d,-1)
    r=xp.sqrt(xp.where(r2>0,r2,1.))
    t=xp.clip(3.3-r,0.,1.)
    a=r2*xp.sqrt(3.)/(2*xp.pi)
    # Evaluate w e^(2i theta) and w e^(6i theta) as smooth polynomials.
    pref=xp.exp(3-3*a)*t**3*(10-15*t+6*t*t)
    z=(d[:,:,0]+1j*d[:,:,1])**2*xp.sqrt(3.)/(2*xp.pi)
    q=pref*a*a*z
    s=xp.where(xp.arange(n)<up,1.,-1.)
    def norm(y):
        v=y.sum(1)
        return xp.real(v*xp.conj(v)).mean()
    F=xp.stack([norm(q),norm(q*s[:,None]*s[None,:]),norm(pref*z**3)])
    y=xp.asarray(coeff)@(F-xp.asarray(mu))
    return .5*xp.log1p(2*y+2*y*y)
if __name__=='__main__':
    from hold import *
    m=json.load(open(rootm/'frozen.json'))
    u=np.array(m['models']['local']);mu=np.array(m['mu'])
    x=np.load(cache/'hold74_30.npy')[:,:2,7:].reshape(-1,n,2).copy()
    def fun(xp,x):return correction(xp,x,37,g.L,u[::2][:3],mu[::2][:3])
    F,G,_=features(x,True)
    y=(F-mu)@u
    W=1+2*y+2*y*y
    f=np.array([fun(np,t) for t in x])
    err=max(abs(f-.5*np.log(W)))
    eps=1e-5;I=eps*np.eye(2*n).reshape(-1,n,2)
    grad=np.array([(fun(np,x[0]+a)-fun(np,x[0]-a))/(2*eps) for a in I])
    ge=max(abs(grad-(u@G[0])*(1+2*y[0])/W[0]))
    assert err<1e-10 and ge<1e-7
    ans=dict(numpy=err,finite_difference=ge)
    try:
        import jax
        jax.config.update('jax_enable_x64',True)
        import jax.numpy as jnp
        a,b=jax.value_and_grad(lambda x:fun(jnp,x))(jnp.asarray(x[0]))
        ans.update(jax_value=float(abs(a-f[0])),jax_gradient=float(abs(np.asarray(b).flatten()-grad).max()))
        assert ans['jax_gradient']<1e-7 and ans['jax_value']<1e-10
    except ImportError:pass
    print(ans);(rootm/'portable.json').write_text(json.dumps(ans,indent=1))
