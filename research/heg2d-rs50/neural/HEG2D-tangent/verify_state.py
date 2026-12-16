# SPDX-License-Identifier: Apache-2.0
"""Independent reciprocal plus quarter physical wavefunction and Cartesian checks."""
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from state import wrap,adapter
from kernel35 import *
from check_units import check

def build(instance,base_builder=None):
    p=instance['params']
    r,up=p['rs'],p['N_up']
    n=up+p['N_dn']
    L=r*np.sqrt(np.pi*n)
    base=(base_builder or adapter(True).build)(instance)
    i,h=np.triu_indices(n,1)
    gamma=j.asarray(np.where((i<up)==(h<up),1/3,1.))
    def radial(x):
        z=x.reshape(-1,n,2)
        d=L/j.pi*j.linalg.norm(j.sin(j.pi*(z[:,i]-z[:,h])/L),axis=-1)
        return j.sum(gamma*d*j.exp(-(4*d/r)**2),axis=1)
    def inner(params,x):
        sign,val=base(params,x)
        return sign,val-radial(x)
    app=wrap(instance,inner,reciprocal(r))
    def apply(params,y):
        sign,val=app(params,y)
        return sign,val+radial(y)
    return apply

def validate(k):
    n,r,up,L=box(k)
    raw=raw_data(k)['rows'][:4,0]
    Path('archive').mkdir(exist_ok=True)
    np.savez('archive/'+k+'.npz',point=raw)
    check(k)
    inst=json.loads(Path('instances',k+'.json').read_text())
    p=params(k)
    base=adapter(True).build(inst)
    app=build(inst)
    x,u=positions(raw,n)
    f,g=features(x,L,r)
    C,G=gauss(x,L,up,r/4)
    grad=u+g[:,:,ids]@reciprocal(r)-G
    sg,log=base(p,x.reshape(len(x),-1)*L)
    y=x.copy()
    for _ in range(8):
        D,H=fields(y,u,n/26)[2:4]
        grad=np.linalg.solve(np.eye(2*n)+H/8,grad[...,None])[...,0]
        y+=D.reshape(y.shape)/8
    Y,Q=gauss(y,L,up,r/4)
    ex=y.copy()
    ex[:,[0,1]]=ex[:,[1,0]]
    signs,a=jax.jit(app)(p,np.vstack([y,ex,(y+.296)%1]).reshape(-1,n*2)*L)
    np.testing.assert_array_equal(signs,np.r_[sg,-sg,sg])
    err=float(abs(a.reshape(3,-1)-log-f[:,ids]@reciprocal(r)-Y+C).max())
    h=jax.jit(jax.grad(lambda z:app(p,z[None]*L)[1][0]))(y[0].ravel())
    diff=float(abs(h-grad[0]-Q[0]).max())
    print(k,err,diff,flush=True)
    assert err<1e-8 and diff<1e-6
    jax.clear_caches()
    return dict(log_error=err,grad_error=diff)

if __name__=='__main__':
    save('verification.json',{k:validate(k) for k in [new[0],new[-1],near[0],far[1]]})
