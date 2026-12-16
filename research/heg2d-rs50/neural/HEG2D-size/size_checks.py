# SPDX-License-Identifier: Apache-2.0
"""Independent Cartesian units, sign, gradient and compression tests."""
import jax
jax.config.update('jax_enable_x64',True)
from size_eval import *
import _state, pressure
from verify_state import build as outer

def build_base(inst):
    # Cutoff in bohr is stored explicitly in every checkpoint.
    def apply(p,x):
        # p can be traced. Replace only the radial cutoff inside the builder.
        return _state.build(dict(inst,cutoff=p['cutoff']))(p,x)
    return apply

def build(inst):
    return outer(inst,build_base)

def checks(k,state,folder,cand):
    n,r,up,L=box(k)
    p=dict(np.load(state))
    inst=json.loads(Path('instances',k+'.json').read_text())
    data=np.load(Path(folder,k+'.npz'))
    raw=data['rows'][:4,0]
    x,u=positions(raw,n)
    base=build_base(inst)
    def log(q):return base(p,q[None])[1][0]
    def derivatives(q):
        g=jax.grad(log)(q)
        return g*L,-.5*(jax.numpy.trace(jax.hessian(log)(q))+g@g)/n
    h,T=jax.jit(jax.vmap(derivatives))(x.reshape(4,-1)*L)
    e0=float(abs(1e6*(T+raw[:,1])-raw[:,0]).max())
    g0=float(abs(h-u).max())
    from scipy.special import erfc
    a=np.linalg.norm([(i,j) for i in range(-7,8) for j in range(-7,8) if i>0 or (i==0 and j>0)],axis=1)
    b=a[a<3.]
    V=energy(x,L)+(np.sum(erfc(3.5*b)/b)-3.5/np.sqrt(np.pi)-n*np.sqrt(np.pi)/3.5+np.sum(erfc(np.pi*a/3.5)/a))/L
    np.testing.assert_allclose(V,raw[:,1],atol=1e-11,rtol=0)
    assert e0<1e-5 and g0<1e-6
    f,g=features(x,L,r)
    C,G=gauss(x,L,up,r/4)
    grad=u+g[:,:,ids]@reciprocal(r)-G
    sg,l=base(p,x.reshape(len(x),-1)*L)
    y=x.copy()
    for _ in range(8):
        D,H=fields(y,u,n/26)[2:4]
        grad=np.linalg.solve(np.eye(2*n)+H/8,grad[...,None])[...,0]
        y+=D.reshape(y.shape)/8
    Y,Q=gauss(y,L,up,r/4)
    ex=y.copy()
    ex[:,[0,1]]=ex[:,[1,0]]
    fn=build(inst)
    signs,v=jax.jit(fn)(p,np.vstack([y,ex,(y+.296)%1]).reshape(-1,n*2)*L)
    np.testing.assert_array_equal(signs,np.r_[sg,-sg,sg])
    err=float(abs(v.reshape(3,-1)-l-f[:,ids]@reciprocal(r)-Y+C).max())
    z=jax.jit(jax.grad(lambda q:fn(p,q[None]*L)[1][0]))(y[0].ravel())
    diff=float(abs(z-grad[0]-Q[0]).max())
    print(k,e0,g0,err,diff,flush=True)
    assert err<1e-8 and diff<1e-6
    pressure.params=lambda name:p
    pressure.raw_data=lambda name:data
    pressure.new=[]
    pressure.build=build_base
    stress=pressure.test_pressure(k,delta_fn(cand,p['p']))
    jax.clear_caches()
    return dict(energy=e0,base_gradient=g0,outer_log=err,outer_gradient=diff,stress=stress)

if __name__=='__main__':
    save('checks.json',{k:checks(k,Path('models',k,'params.npz'),'draws',candidates(k)) for k in cells})
