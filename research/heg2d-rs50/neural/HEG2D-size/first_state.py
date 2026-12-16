# SPDX-License-Identifier: Apache-2.0
"""Physical-coordinate wavefunctions and independent derivative validation."""
from first_combo import *
import cell_state,cell_eval,cell26
import jax
def native(k,r):
    p=list(cell26.params(False,r,False))
    u,c,q,w,bb,a,bc,coeff=at(k,r)
    d=cell26.geometry(False)[-1]
    p[6]=q[np.searchsorted(nb.SHELLS,d)]
    p[8:15]=[u,c,w,bb,a,bc,coeff]
    return cell_eval.state(False,r,parameters=tuple(p))
def model(k,r,flow=True,shape=True):
    """Batch of 52 Cartesian coordinates per configuration, in bohr."""
    base=native(k,r)
    if not flow:
        if shape:raise ValueError('shape update requires the 16-step map')
        return jax.vmap(lambda x:base(x/(r*np.sqrt(26*np.pi))))
    a=ap.read('plan')['arms']['shape']
    v=ap.adapt(a['b'],False,r)[64:74]
    mu=a['offset']*np.sqrt(r/50)
    def correction(x,y,f):return ap.cap(f@v-mu)[0]
    return cell_state.build(False,r,m=16,key='old',correction=correction if shape else None,native=base)
def verify(name,k):
    r,x,*_=source(name)
    x=x[::600][:3]
    p=at(k,r)
    s=r/50
    e,o,g=batch(x,p)
    rng=np.random.default_rng(98)
    d=rng.normal(size=958)*.01
    def change(eps):return logs(x,assign(at(k,r),vector(p)+eps*d))
    err={'parameter_direction':abs((change(1.e-5)-change(-1.e-5))/2.e-5-o@d).max()}
    fn=native(k,r)
    def E(t):
        v=lambda z:fn(z)[1]
        a=jax.grad(v)(t)
        return -.5*(a@a+jax.numpy.trace(jax.hessian(v)(t)))/(26*(L*s)**2)
    t=x.reshape(-1,52)
    ke=np.array(jax.jit(jax.vmap(E))(t))
    err['kinetic_Ha']=abs(ke-(e-potentials(x))/s**2).max()
    y,J,_=ap.flow(x,False)
    F,G=cb.features(x,False,r)
    v=cb.vector(r,16,'old')
    a=ap.read('plan')['arms']['shape']
    b=ap.adapt(a['b'],False,r)[64:74]
    f,h=ap.cap(F[:,:10]@b-a['offset']*np.sqrt(s))
    target=logs(x,p)+F@v+f
    dx=g+G@v+(G[:,:,:10]@b)*h[:,None]
    dy=np.linalg.solve(J.transpose(0,2,1),dx[:,:,None])[:,:,0]
    app=model(k,r)
    def one(z):
        sg,l=app(z[None]*(L*s))
        return l[0],sg[0]
    (val,sg),der=jax.jit(jax.vmap(jax.value_and_grad(one,has_aux=True)))(y.reshape(-1,52))
    np.testing.assert_array_equal(sg,[wave(z,p,1.,4.)[0] for z in x])
    err['log']=abs(np.asarray(val)-target).max()
    err['derivative']=abs(np.asarray(der)-dy).max()
    print(name,k,err,flush=True)
    assert max(err.values())<1.e-6 and err['kinetic_Ha']<1.e-10
    jax.clear_caches()
    return err
if __name__=='__main__':
    save('validation',{k:verify(n,k) for n,k in [('repeat','warm2'),('out','shift2')]})
