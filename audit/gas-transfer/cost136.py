"""Estimate the strict FCC replay cost with 32 walkers and a small battery."""

import json
import time
from pathlib import Path
import numpy as np
from engine import Engine
from states30 import load


def main():
    I, models = load(30)
    p = models["parent"]
    E = Engine(I, p, "double")
    x = (np.random.default_rng(1363000).random((32, 136, 3)) * 30 * E.cell.box).reshape(32, -1)

    def cost(fn):
        start = time.monotonic()
        a = fn()
        return a, time.monotonic() - start

    out = {}
    for drift in [0, 1]:
        (x, l, ac), wall = cost(lambda: E.sample(p, x, 2.0, 10, 1363010 + drift, drift=drift))
        out["drift" if drift else "plain"] = dict(wall_s=wall, accept=ac)
    (e, l, sg, *_), out["energy_s"] = cost(lambda: E.energy(p, x))
    (v, s, _, o), out["derivatives_s"] = cost(lambda: E.run(p, x, 2))
    np.testing.assert_allclose(l, v, rtol=0, atol=1e-7)
    np.testing.assert_array_equal(s, sg)
    q = p["cq"]
    d = np.random.default_rng(1363019).normal(size=q.shape)
    b = o[:, E.where["cq"]] @ d.ravel()
    u, t, *_ = E.run({**p, "cq": q + d}, x)
    out["derivative_residual"] = float(abs(t * s * np.exp(u - v) - 1 - b).max())
    out["walkers"] = len(e)
    print(out, flush=True)
    Path("cost.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    assert out["derivative_residual"] < 1e-6


if __name__ == "__main__":
    main()
