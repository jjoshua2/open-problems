"""Verify the fitted kernels on held-out inputs. Real wavefunction away from nodes."""

import sys
import hashlib
import json
import time
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
import state
from bank import Engine, I, P
from qrec_verify import continuum as C
from train import squeeze


def verify(extremes=False):
    jax.config.update("jax_enable_x64", True)
    if extremes:
        # Fixed first interval only. Test the highest local energy and both
        # endpoints of the relative log-amplitude range, with every row retained.
        with np.load("reverse-000.npz", allow_pickle=False) as r:
            x = np.load("confirm.npz", allow_pickle=False)["x"][:64]
            assert hashlib.sha256(x.tobytes()).hexdigest() == str(r["positions_sha256"])
            d = r["original"][:, :, 1] - r["rows"][:, :, 1]
            indices = list(map(int, (r["rows"][:, :, 0].argmax(), d.argmin(), d.argmax())))
            y = x.reshape(-1, 192)[indices]
        tags = ["fourth", "parent"]
        dst = "extremes.json"
    else:
        tags = ["order", "fourth", "control"]
        dst = "variants.json"
        x = np.load("fit.npz")["x"]
        assert x.shape == (192, 64, 192)
        # Both starts among the held-out chains, plus a compressed contact.
        y = np.stack([x[0, 1], x[-1, 33], squeeze(Engine(I, P, "double"), x[0, 3:4], 0.55)[0]])
    cell = C.cell_from_instance(I)
    potential = np.asarray(jax.jit(jax.vmap(C.Ewald.build(cell.A).energy_fn(64)))(y))
    start = time.monotonic()
    apply = state.build(I)
    summary = {
        "positions": hashlib.sha256(y.tobytes()).hexdigest(),
        "jax": jax.__version__,
        "columns": ["log", "gradient", "kinetic", "gradient_kinetic", "potential", "total"],
        "errors": {},
    }

    def reference(p, x):
        def logabs(z):
            return apply(p, z[None])[1][0]

        g, pull = jax.vjp(jax.grad(logabs), x)

        # Trace Hessian in small row batches to bound peak memory.
        def diag(e):
            return jnp.dot(pull(e)[0], e)

        lap = jax.lax.map(diag, jnp.eye(192), batch_size=8).sum()
        phase, log = apply(p, x[None])
        return phase[0], log[0], g, -0.5 * (lap + g @ g), 0.5 * (g @ g)

    if extremes:
        summary["flat_indices"] = indices
    for tag in tags:
        p = P if tag == "parent" else dict(np.load(tag + ".npz", allow_pickle=False))
        E = Engine(I, p, "double")
        e, l, s, lap, g2 = E.energy(p, y)
        plain, sg, _, _ = E.run(p, y)
        drift, ss, g, _ = E.run(p, y, 1)
        # Capture the individual pytree so the reference uses each actual layout.
        ref = jax.jit(lambda a, p=p: reference(p, a))
        errors = []
        for j, a in enumerate(y):
            sign, log, grad, t, tg = ref(a)
            assert float(sign) == s[j] == sg[j] == ss[j] and abs(s[j]) == 1
            scale = 1e6 / 64
            kt = -(lap[j] + g2[j]) / (2 * 80**2)
            err = [
                max(abs(float(log) - v[j]) for v in (l, plain, drift)),
                float(abs(grad - g[j]).max()),
                (float(t) - kt) * scale,
                (float(tg) - g2[j] / (2 * 80**2)) * scale,
                (potential[j] - e[j] + kt) * scale,
                (float(t) + potential[j] - e[j]) * scale,
            ]
            print(
                tag,
                j,
                "errors",
                np.round(err, 10),
                "seconds",
                time.monotonic() - start,
                flush=True,
            )
            errors.append(err)
        summary["errors"][tag] = errors
        summary["seconds"] = time.monotonic() - start
        Path(dst).write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
        assert (np.abs(errors) < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]).all()
        jax.clear_caches()


if __name__ == "__main__":
    verify("--extremes" in sys.argv)
