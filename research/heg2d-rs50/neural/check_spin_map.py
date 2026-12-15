# SPDX-License-Identifier: Apache-2.0
"""Compare the inverse map adapter to forward differentiation on both spin states."""
import json
from pathlib import Path
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as j
import state_learned
import state_spin_map
from spin_map import field, jac, STEP, K, P, spin, change, potential, DEN
from modes import L
from fit_modes import digest, OUT

instance = json.loads(Path("../instance.json").read_text())
base = state_learned.build(instance)
trial = state_spin_map.build(instance)


def forward(v):
    y = v.reshape(26,2)
    z = (y[:,None,:]-y[None,:,:])@j.asarray(K.T)
    signs = j.asarray(spin[:,None]*spin[None,:])
    u = j.mean(j.sin(z)*signs[:,:,None],axis=1)@j.asarray(P)
    return v+STEP*u.ravel()


def logpsi(fn,p,v):
    return fn(p,v[None,:]*L)[1][0]


@jax.jit
def derivatives(p,v):
    x = forward(v)
    a = jax.jacfwd(forward)(v)
    g = jax.grad(lambda y: logpsi(base,p,y))(v)
    h = jax.hessian(lambda y: logpsi(base,p,y))(v)
    u = j.linalg.solve(a.T,g)
    # H_y = A^T H_x A + sum_i (grad_x)_i Hessian_y X_i
    d = jax.hessian(lambda y: u@forward(y))(v)
    ai = j.linalg.inv(a)
    hx = ai.T@(h-d)@ai
    kinetic = -(j.trace(hx)+u@u)/DEN
    refg = jax.grad(lambda y: logpsi(trial,p,y))(x)
    refh = jax.hessian(lambda y: logpsi(trial,p,y))(x)
    direct = -(j.trace(refh)+refg@refg)/DEN
    dlog = jax.jvp(lambda y:j.linalg.slogdet(jax.jacfwd(forward)(y))[1],(v,),(g,))[1]
    return x,a,g,u,refg,kinetic,direct,(u@u-g@g-dlog)/DEN


def run():
    rng = np.random.default_rng(975420)
    checks = []
    for b in (310052,685120):
        path = OUT/f"low_spin_{b}.npz"
        assert digest(path) == json.loads((OUT/f"lowfit_{b}.json").read_text())["models"]["spin"]["sha256"]
        p = dict(np.load(path))
        for y in rng.random((3,26,2)):
            x,a,g,u,refg,kin,ref,delta = map(np.asarray,derivatives(p,j.asarray(y.ravel())))
            w,corr = change(y[None],g[None],STEP)
            shift = potential(x.reshape(1,26,2))-potential(y[None])
            np.testing.assert_allclose(x,(y+STEP*field(y[None])[0]).ravel(),atol=1e-13,rtol=0)
            np.testing.assert_allclose(a,jac(y[None],STEP)[0],atol=1e-13,rtol=0)
            np.testing.assert_allclose(w,np.linalg.slogdet(a)[1],atol=1e-12,rtol=0)
            np.testing.assert_allclose(u,refg,atol=1e-7,rtol=1e-9)
            np.testing.assert_allclose(kin,ref,atol=1e-9,rtol=0)
            np.testing.assert_allclose(corr,delta+shift,atol=1e-10,rtol=0)
            xx = x.reshape(26,2)
            perm = xx.copy()
            perm[[0,1]] = xx[[1,0]]
            wrap = xx.copy()
            wrap[15,0] += 1
            sign,logs = trial(p,j.asarray(np.stack([xx,perm,wrap]).reshape(3,52)*L))
            s,l = base(p,j.asarray(y.reshape(1,52)*L))
            np.testing.assert_array_equal(sign,[s[0],-s[0],s[0]])
            np.testing.assert_allclose(logs,l[0],atol=1e-8,rtol=0)
            checks.append(dict(base=b,kinetic_error=float(abs(kin-ref)),
                               correction_error=float(abs(corr-delta-shift)[0]),
                               log_error=float(max(abs(logs-l[0])))))
    print(json.dumps(checks,indent=2,allow_nan=False))


if __name__ == "__main__":
    run()
