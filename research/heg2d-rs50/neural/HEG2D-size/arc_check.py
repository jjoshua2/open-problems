# SPDX-License-Identifier: Apache-2.0
"""Forward and inverse checks, including the direct charge guide."""
from arc_state import *
from refine_neural import N,L,inst,params
def probes(x):
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=(.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,N,2)
    def press(y):
        e=y.reshape(len(c),-1)
        a=e[1:]-e[:1]+52*np.log(c[1:,None])
        assert np.isfinite(a).all()
        return float(a.max())
    return z,press
def verify(name):
    t,p=sources(name)
    inst,L,fn=spec(name)
    co=dict(np.load(root/(name+'_model.npz') if name in ('dense','metric') else params))
    q={**co,'p':co['p'].copy()}
    q['p'][:8]+=p
    x,u=positions(t['rows'][:8,0],N)
    c=locked(name).get("cap_shift",0.)
    def proposal(q,y):
        sig,full=fn(q,y)
        if c==0:return sig,full
        _,base=fn(dict(q,p=j.asarray(q["p"]).at[16].set(0.)),y)
        return sig,full+c*(full-base)
    log=lambda y:proposal(q,y[None])[1][0]
    def kinetic(y):
        g=jax.grad(log)(y)
        return -.5*(g@g+j.trace(jax.hessian(log)(y)))/N
    T=jax.jit(jax.vmap(kinetic))(x[:4].reshape(4,-1)*L)
    err=[float(abs(1e6*(T+t['rows'][:4,0,1])-t['proposal'][:4,0]).max())]
    jax.clear_caches()
    z,press=probes(x)
    apply=jax.jit(fn)
    sig,a=apply(co,z.reshape(-1,52)*L)
    sg,b=jax.jit(proposal)(q,z.reshape(-1,52)*L)
    extra=0
    if c:
        from arc_angular import corr
        if name=='metric':
            from energy26 import capped,field
            extra=c*np.array([capped(field(pt,co['ec'],co['p'][16]),4.)[0] for pt in z])
        else:extra=c*corr(z)[0][:,0]
        np.testing.assert_allclose(extra[:8],c*t['cap'].reshape(24,80)[:8,0],atol=1e-8)
    np.testing.assert_array_equal(sg,sig)
    err.extend([float(abs(b-a-shift(z,p)-extra).max()),float(abs(b[:8]-t['log'][:8,0]).max())])
    stress=dict(tilt=press(2*b),base=press(2*a))
    F,G=features(z,L,inst["params"]["rs"])
    A=np.column_stack([F[:,ids],np.asarray(jax.jit(jax.vmap(local(k)))(z))])
    B=np.concatenate([G[:8,:,ids],basis(x,k)[1][:,:,:24]],axis=2)
    ld=np.zeros(len(z))
    cases=locked(name)['pred']
    length=32 if name in ('far','bridge','balance') else 24
    v=np.array(cases[str(length)]['fit']['b'])[:28]
    g=u+B@v
    for i in range(1,max(map(int,cases))+1):
        D,H=fields(z,np.zeros((len(z),52)),1.)[2:4]
        J=np.eye(52)+H/8
        signs,l=np.linalg.slogdet(J)
        assert (signs>0).all()
        ld+=l
        z+=D.reshape(z.shape)/8
        if i<=length:g=np.linalg.solve(J[:8],g[:,:,None])[:,:,0]
        if i==length:y=z[:8].copy()
        for tag,d in cases.get(str(i),{}).items():
            assert np.all(np.array(d['b'][28:])==0)
            stress[str(i)+'_'+tag]=press(2*(a+A@d['b'][:28])+ld)
    print('stress',max(stress.values()),err,flush=True)
    app=build(inst,length,'fit',name)
    def one(r):
        sg,m=app(co,r[None]*L)
        return m[0],sg[0]
    flip=y.copy()
    flip[:,[0,1]]=flip[:,[1,0]]
    pts=np.concatenate([y,flip,(y+.23)%1])
    (vals,sg),grad=jax.jit(jax.vmap(jax.value_and_grad(one,has_aux=True)))(pts.reshape(len(pts),-1))
    np.testing.assert_array_equal(sg,np.r_[sig[:8],-sig[:8],sig[:8]])
    err.extend([float(abs(vals.reshape(3,8)-a[:8]-A[:8]@v).max()),float(abs(grad[:8]-g).max())])
    assert max(err)<1e-6
    print('checked',err,flush=True)
    return dict(errors=err,stress=stress)
if __name__=='__main__':
    for name in sys.argv[1:]:save(root/(name+'_checks.json'),verify(name))
