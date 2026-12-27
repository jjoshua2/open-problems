"""Exercise the Fourier reduction and paired estimator against independent identities."""
from pathlib import Path
import json
import numpy as np
import jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as jnp
import square
import basis2
import scan
import paired
import closure


def check():
    model = json.loads(Path('followup/models.json').read_text())['models']['primary']
    x = np.load('39/390253.npz')['x'][:,::96].reshape(-1,42)
    x = np.ascontiguousarray(x)
    f,g,lap = basis2.features(x[:64])
    direct = scan.features(x[:64])
    for j,name in enumerate(basis2.NAMES):
        if name in direct:
            np.testing.assert_allclose(f[:,j],direct[name],rtol=0,atol=1e-12)
    # Compare all low-shell powers and the older triangle, including derivatives.
    f0,g0,l0 = closure.columns(x[:64])
    for j,key in enumerate(['P04','P33','P24',None,'P15','P25',basis2.T20]):
        proj = np.zeros(f.shape[1])
        if key is None:
            proj[basis2.NAMES.index('P05')] = 1/3
            proj[basis2.NAMES.index('P34')] = 2/3
        else:
            proj[basis2.NAMES.index(key)] = 1
        for calc, truth in ((f@proj,f0[:,j]), (g@proj,g0[:,j]),(lap@proj,l0[:,j])):
            np.testing.assert_allclose(calc,truth,rtol=0,atol=1e-12)
    # Check primary values, derivatives and Laplacian against independent JAX expressions.
    u,du,lu = basis2.changes(f,g,lap,model)
    def one(v):
        return square.correction(v[None,:])[0]
    def parts(v):
        return one(v),jax.grad(one)(v),jnp.trace(jax.hessian(one)(v))
    calc = jax.jit(jax.vmap(parts))(x[:64])
    error = {}
    for k,exact,observed in zip(['value','gradient','laplacian'],[u,du,lu],calc):
        np.testing.assert_allclose(exact,observed,rtol=0,atol=1e-11)
        error[k] = float(abs(exact-np.asarray(observed)).max())
    ref = jax.jit(square.correction)
    old = np.asarray(ref(x))
    r = x.reshape(-1,21,2)
    for name,v in [('exchange',r[:,::-1,:]),('rotate',r[:,:,::-1]*[1,-1]),
                   ('reflect',r*[-1,1]),('translate',r+[17.,-9.]),
                   ('wrap',r+np.random.default_rng(3081).integers(-1,2,size=r.shape)*basis2.L)]:
        err = np.max(abs(old-np.asarray(ref(v.reshape(x.shape)))))
        assert err<1e-11
        error[name] = float(err)
    result = dict(max_errors=error,n_derivatives=len(u),n_symmetry=len(old))
    Path('followup/evidence/basis-check.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result,flush=True)


def ratios():
    # An independent jackknife on whole chains and a known exact 1D periodic model.
    rng = np.random.default_rng(59)
    y = rng.uniform(-np.pi,np.pi,(128,2048))
    v = .25*np.cos(y)
    cost = .5*.25**2*np.sin(y)**2
    local = .5*v-cost
    e = np.cos(y)
    out = paired.compare(e,{'trial':(v,cost,local)},dict(d=('trial','parent'),r=('parent','trial')))
    a = out['shifts']['d']
    b = out['shifts']['r']
    w = np.exp(2*v)
    for method,shift in [('local',local),('gradient_cost',cost)]:
        q = a[method]
        np.testing.assert_allclose(q['delta'],-b[method]['delta'])
        np.testing.assert_allclose(q['se'],b[method]['se'])
        np.testing.assert_allclose(q['delta'],np.average(e+shift,weights=w)-e.mean())
        keep = np.arange(len(e))
        loo = np.array([np.average((e+shift)[keep!=i],weights=w[keep!=i])-e[keep!=i].mean() for i in keep])
        np.testing.assert_allclose([loo.min(),loo.max()],q['loo'])
        np.testing.assert_allclose(loo.std()*np.sqrt(len(loo)-1),q['se'],rtol=.005)
    assert abs(a['local']['delta']-a['gradient_cost']['delta'])<.001
    print('paired estimator OK',flush=True)


if __name__=='__main__':
    ratios()
    check()
