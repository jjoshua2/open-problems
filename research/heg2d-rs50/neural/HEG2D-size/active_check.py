# SPDX-License-Identifier: Apache-2.0
"""Test the capped reference inside the nonlinear part of the cap, off the sampled liquid."""
from corrected import *
from size_checks import build_base,jax

def check_cap():
    os.environ['HEG_INSTANCE']='instances/'+rare40+'.json'
    import _safe as core
    inst=json.loads(Path(os.environ['HEG_INSTANCE']).read_text())
    p=dict(np.load(weight('capped')))
    n,r,up,L=box(rare40)
    par=core.from_patunz(p)
    f=build_base(inst)
    def log(q):return f(p,q[None]*L)[1][0]
    def one(q):
        g=jax.grad(log)(q)
        return log(q),g,-.5*(jax.numpy.trace(jax.hessian(log)(q))+g@g)/(n*L**2)
    x=np.random.default_rng(912).uniform(.43,.57,size=(4,n,2))
    l,g,e=jax.jit(jax.vmap(one))(x.reshape(4,-1))
    old=np.array([core.logpsi(z,*par)[1] for z in x])
    ana=[core.kinetic_with_grad(z,*par) for z in x]
    from _sampler import logpsi
    diff=np.array([logpsi(z,*par)[1] for z in x])-old
    assert diff.min()>10
    np.testing.assert_allclose(l,old,atol=1e-7,rtol=0)
    np.testing.assert_allclose(g,[a[1] for a in ana],atol=1e-6,rtol=1e-8)
    np.testing.assert_allclose(e,[a[0] for a in ana],atol=1e-7,rtol=1e-8)
    save('active.json',dict(log_change=diff,kinetic_error=np.asarray(e)-[a[0] for a in ana]))
if __name__=='__main__':check_cap()
