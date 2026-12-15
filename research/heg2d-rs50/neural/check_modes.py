# SPDX-License-Identifier: Apache-2.0
"""Check the complete log amplitude and kinetic energy against autodiff."""
import json
from pathlib import Path

import jax
import jax.numpy as j
import numpy as np

import learned
import modes
import sample_modes
import state_modes

jax.config.update("jax_enable_x64", True)
apply = state_modes.build(json.loads(Path("../instance.json").read_text()))


def log(p, x):
    return apply(p, x.reshape(1, 52)*modes.L)[1][0]


@jax.jit
def reference(p, x):
    g = jax.grad(log, 1)(p, x)
    h = jax.hessian(log, 1)(p, x)
    s, v = apply(p, x.reshape(1, 52)*modes.L)
    return s[0], v[0], -(j.trace(h)+g@g)/modes.DEN


def check(path):
    p = dict(np.load(path, allow_pickle=False))
    args = tuple(p[key] for key in learned.KEYS)
    d = p["modes"]
    errors = []
    for x in np.random.default_rng(158705).random((4, 26, 2)):
        s, v = learned.wave(x, args)
        e, g = sample_modes.observables(x, args)
        f, a, k = modes.operators(x, g[None, :])
        v += f[0]@d
        e += a[0]@d-d@k[0]@d
        sign, val, kin = reference(p, j.asarray(x.ravel()))
        exact = float(kin)+learned.nb.potential(x)/(26*modes.L)
        assert s == float(sign)
        np.testing.assert_allclose([v, e], [float(val), exact], atol=1e-9, rtol=0)
        errors.append([abs(v-float(val)), abs(e-exact)])
    print(path, "max log and energy errors", np.max(errors, axis=0))


if __name__ == "__main__":
    modes.check()
    for base in sample_modes.SPLITS:
        for arm in ("power", "full"):
            check(f"mode-results/{arm}_{base}.npz")
