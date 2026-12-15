# SPDX-License-Identifier: Apache-2.0
"""Validate both legacy parity and the trained state independently with JAX."""
import json
from pathlib import Path
import sys
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as j
import learned as m
import state_learned

apply = state_learned.build(json.loads(Path("../instance.json").read_text()))


def log(p,x):
    return apply(p,x.reshape(1,52)*m.nb.L)[1][0]


@jax.jit
def reference(p,x):
    g = jax.grad(log,1)(p,x)
    h = jax.hessian(log,1)(p,x)
    return -(j.trace(h)+g@g)/m.ang.DEN, jax.grad(log,0)(p,x)


def check(path):
    old = m.load()
    state = m.load(path)
    for key in m.KEYS[:3]:
        np.testing.assert_array_equal(state[key],old[key])
    for key in ("proj","bias"):
        assert np.array_equal(old[key],state[key]) == path.startswith("fixed")
    args = tuple(state.values())
    p = jax.tree.map(j.asarray,state)
    results = []
    for x in np.random.default_rng(30852).random((3,26,2)):
        e,f,a,k = m.ang.observables(x,tuple(old.values())[:7])
        t = old["theta"]
        np.testing.assert_allclose(m.observables(x,tuple(old.values()))[0],
                                   e+a@t-t@k@t,atol=1e-9,rtol=0)
        e,o = m.observables(x,args)
        flat = j.asarray(x.ravel())
        kin,grad = reference(p,flat)
        exact = float(kin)+m.nb.potential(x)/(26*m.nb.L)
        columns = np.concatenate([np.asarray(grad[name]).ravel() for name in m.FIT])
        assert columns.size == 1075
        np.testing.assert_allclose(e,exact,atol=1e-9,rtol=0)
        np.testing.assert_allclose(o,columns,atol=1e-7,rtol=1e-9)
        sign,l = m.wave(x,args)
        s,ref = apply(p,flat.reshape(1,52)*m.nb.L)
        assert float(s[0]) == sign
        np.testing.assert_allclose(l,ref[0],atol=1e-9,rtol=0)
        y = x.copy()
        y[[0,4]] = x[[4,0]]
        np.testing.assert_allclose(m.wave(y,args),[-sign,l],atol=1e-8,rtol=0)
        z = x.copy()
        z[18,0] += 1
        np.testing.assert_allclose(m.wave(z,args),[sign,l],atol=1e-8,rtol=0)
        results.append(dict(energy_error=abs(e-exact),max_error=float(max(abs(o-columns))),
                            projection_error=float(max(abs(o[971:]-columns[971:]))),
                            log_error=abs(l-float(ref[0]))))
    print(json.dumps(dict(path=path,sha256=m.digest(path),checks=results,columns=1075,
                          exchange=True,periodic=True,original_parity=True),indent=2))


if __name__ == "__main__":
    check(sys.argv[1])
