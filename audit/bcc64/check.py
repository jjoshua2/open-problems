"""Independent x64 check of the sampling and energy paths, with the upstream Ewald potential."""

import hashlib
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import jax
import numpy as np
import state
from bank import Engine, I, P, lattice_of
from qrec_verify import continuum as C


def probe(name, source):
    jax.config.update("jax_enable_x64", True)
    p = P if name == "parent" else dict(np.load(name + ".npz", allow_pickle=False))
    E = Engine(I, p, "double")
    rng = np.random.default_rng(8064209)
    x = 80 * np.concatenate(
        (
            lattice_of(I)[1] + rng.normal(size=(2, 64, 3)) * 0.21,
            rng.random((1, 64, 3)) * E.cell.box,
        )
    ).reshape(3, -1)
    if source != "-":
        v = np.load(source + ".npz")["x"]
        x = np.concatenate([x, v[0, [0, v.shape[1] // 2]], v[-1, [-1, 1]]])
    comp, l, s, lap, g2 = E.energy(p, x)
    plain, sg, _, _ = E.run(p, x)
    drift, ss, g, _ = E.run(p, x, 1)
    cell = C.cell_from_instance(I)
    model = SimpleNamespace(apply=state.build(I))
    entry = C.logpsi_fn(model, p)

    def f(y):
        a = entry(y[None])[0]
        return a.real, a

    deriv = jax.jit(jax.value_and_grad(f, has_aux=True))
    energy = jax.jit(C.local_energy_parts_fn(model, p, cell, C.Ewald.build(cell.A), "revrev"))
    data = []
    for j, y in enumerate(x):
        (_, log), grad = deriv(y)
        a, b, c = (float(t[0].real) for t in energy(y[None]))
        assert s[j] == ss[j] == sg[j] == np.sign(np.cos(log.imag))
        err = [
            max(abs(float(log.real) - v[j]) for v in (plain, drift, l)),
            float(np.max(abs(grad - g[j]))),
            (a - comp[j]) * 1e6 / 64,
            (b + (lap[j] + g2[j]) / (2 * 80**2)) * 1e6 / 64,
            (c - g2[j] / (2 * 80**2)) * 1e6 / 64,
            (a - b - comp[j] - (lap[j] + g2[j]) / (2 * 80**2)) * 1e6 / 64,
        ]
        print(name, j, err, flush=True)
        data.append(err)
    report = {
        "jax": jax.__version__,
        "case": name,
        "bank": source,
        "x_sha256": hashlib.sha256(x.tobytes()).hexdigest(),
        "columns": ["log", "gradient", "energy", "kinetic", "gradient_kinetic", "potential"],
        "errors": data,
    }
    Path("check-" + name + ".json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    assert (np.abs(data) < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]).all()


if __name__ == "__main__":
    probe(*sys.argv[1:])
