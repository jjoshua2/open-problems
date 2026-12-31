"""Validate signs, gradients and Laplacians independently using packaged JAX."""

import hashlib
import json
import sys
import time
from pathlib import Path
import jax
import jax.numpy as jnp
import numpy as np
import state
from engine import Engine
from qrec_verify import continuum as C
from states30 import load


def check(rs, names, *, positions=None, output=None, fixture=None):
    t0 = time.monotonic()
    jax.config.update("jax_enable_x64", True)
    I, models = load(rs) if fixture is None else fixture
    if fixture is not None:
        assert positions is not None and I["params"]["rs"] == rs
    E = Engine(I, models["parent"], "double")
    n = E.n
    if positions is None:
        rng = np.random.default_rng(106401)
        y = rng.random((3, n, 3)) * E.cell.box * rs
        if rs != 30:
            from start import lattice_of

            y[0] = rs * (lattice_of(I)[1] + rng.normal(size=(n, 3)) * 0.21)
        else:
            y[0] = E.sample(models["parent"], y[0].reshape(1, -1), 1.0, 24, 3519, drift=0)[
                0
            ].reshape(n, 3)
        y[2] = y[0]
        y[2, 1] = y[2, 0] + rs * np.array([0.23, 0.27, 0.09])
        y = y.reshape(3, -1)
    else:
        y = np.asarray(positions, dtype=np.float64)
        assert y.ndim == 2 and y.shape[1] == 3 * n and len(y) > 0 and np.isfinite(y).all()
    c = C.cell_from_instance(I)
    pot = np.asarray(jax.jit(jax.vmap(C.Ewald.build(c.A).energy_fn(n)))(y))
    apply = state.build(I)

    def ref(p, x):
        def log(z):
            return apply(p, z[None])[1][0]

        g, pull = jax.vjp(jax.grad(log), x)
        trace = jax.lax.map(
            lambda v: pull(v)[0] @ v, jnp.eye(n * 3), batch_size=2 if n == 136 else 8
        ).sum()
        phase, value = apply(p, x[None])
        return phase[0], value[0], g, -0.5 * (trace + g @ g), 0.5 * g @ g

    @jax.jit
    def diagonal(p, x, v):
        def log(z):
            return apply(p, z[None])[1][0]

        def tangent(z):
            return jax.jvp(log, (z,), (v,))[1]

        return jax.jvp(tangent, (x,), (v,))

    plain = jax.jit(apply)

    def streamed(p, x):
        # One forward-over-forward directional derivative at a time.
        phase, value = plain(p, x[None])
        g, d2 = np.empty_like(x), np.empty_like(x)
        for j, v in enumerate(np.eye(len(x))):
            g[j], d2[j] = map(float, diagonal(p, x, v))
            if j % 100 == 0:
                print("axis", j, int(time.monotonic() - t0), flush=True)
        return phase[0], value[0], g, -0.5 * (d2.sum() + g @ g), 0.5 * g @ g

    public = (
        streamed if n >= 136 and (positions is not None or names == ["refit"]) else jax.jit(ref)
    )
    out = dict(
        rs=rs,
        jax=jax.__version__,
        positions_sha256=hashlib.sha256(y.tobytes()).hexdigest(),
        columns=["log", "gradient", "kinetic", "grad_kinetic", "potential", "total"],
        errors={},
    )
    for name in names:
        p = models[name] if name in models else dict(np.load(name + ".npz", allow_pickle=False))
        E = Engine(I, p, "double")
        e, l, s, lap, g2 = E.energy(p, y)
        pl, ps, *_ = E.run(p, y)
        dl, ds, dg, _ = E.run(p, y, 1)
        errors = []
        for i, x in enumerate(y):
            sign, z, grad, kin, gradkin = public(p, x)
            assert float(sign) == s[i] == ps[i] == ds[i] and abs(s[i]) == 1
            k = -(lap[i] + g2[i]) / (2 * rs**2)
            err = [
                max(abs(float(z) - v[i]) for v in (l, pl, dl)),
                float(abs(dg[i] - grad).max()),
                (float(kin) - k) * 1e6 / n,
                (float(gradkin) - g2[i] / (2 * rs**2)) * 1e6 / n,
                (pot[i] - e[i] + k) * 1e6 / n,
                (float(kin) + pot[i] - e[i]) * 1e6 / n,
            ]
            print(name, i, np.round(err, 10), int(time.monotonic() - t0), flush=True)
            errors.append(err)
        out["errors"][name] = errors
        out["seconds"] = time.monotonic() - t0
        Path(output or ("check-" + names[0] + ".json")).write_text(
            json.dumps(out, allow_nan=False, indent=2) + "\n"
        )
        assert (np.abs(errors) < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]).all()


if __name__ == "__main__":
    check(int(sys.argv[1]), sys.argv[2:])
