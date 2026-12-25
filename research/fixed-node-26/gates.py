"""The physics checks of QMBL's verifier on samples of our own, minutes instead of the hours of a full run.

python gates.py <verifier checkout> <entry folder with instance.json and params.npz> samples.npz [error bar of the total energy, hartree] [batch]

samples.npz: x (configurations, N, 2) in units of rs, as newton.py and measure.py write them.  Uses the state's own code, state.py two folders up.
Not covered: what needs the verifier's own chains (R-hat, effective sample size, tails).  Runs in the verifier's Python environment.
"""

import importlib.util
import json
import pathlib
import sys
import time
from types import SimpleNamespace

import numpy as np

if __name__ == "__main__":
    VERIFIER, FOLDER, SAMPLES = sys.argv[1], pathlib.Path(sys.argv[2]), sys.argv[3]
    SIGMA = float(sys.argv[4]) if len(sys.argv) > 4 else 4e-5
    # configurations at once; log psi alone takes four times as many
    CHUNK = int(sys.argv[5]) if len(sys.argv) > 5 else 64
    sys.path.insert(0, VERIFIER)

import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)


def main():
    from qrec_verify import continuum as ct
    from qrec_verify import molecule as ml

    inst = json.loads((FOLDER / "instance.json").read_text())
    spec = importlib.util.spec_from_file_location("state", FOLDER.parent.parent / "state.py")
    state = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(state)
    psi = state.build(inst)
    z = np.load(FOLDER / "params.npz")
    variables = {k: jnp.asarray(z[k]) for k in z.files}
    model = SimpleNamespace(apply=psi, exported=True)
    cell = ct.cell_from_instance(inst)
    rs = inst["params"]["rs"]
    x = np.load(SAMPLES)["x"].reshape(-1, cell.n * cell.dim) * rs
    ewald = ct.Ewald.build(cell.A)
    batch = jax.jit(ct.logpsi_fn(model, variables))

    def logpsi(y):
        """the verifier asks for thousands at once, more than fits here"""
        return jnp.concatenate([batch(y[i : i + 4 * CHUNK]) for i in range(0, len(y), 4 * CHUNK)])

    clock = time.time()
    parts = lambda m: ct.local_energy_parts_fn(model, variables, cell, ewald, m)
    samples = ct.spread_pick(x[None], ml.KINETIC_PATHS_SAMPLES)
    path = dict(length=ct.spacing(cell), seed=1)
    checks = [
        lambda: [ct.hamiltonian_gate(cell, ewald)],
        lambda: [ml.kinetic_paths(parts, samples, ("revrev", "fdpsi"), CHUNK, SIGMA)],
        lambda: ct.continuity_gates(logpsi, x[:64], cell.n, cell.dim, ct.heg_path_vector(cell), **path),
        lambda: [
            ct.compression_gate(logpsi, x[: len(x) // 32 * 32].reshape(-1, 32, x.shape[1]), cell.n, cell.dim, cell=cell)
        ],
        lambda: ct.state_gates(logpsi, cell, x[:64], seed=1),
    ]
    for check in checks:
        for c in check():
            print("pass" if c["pass"] else "FAIL", c["name"], c.get("detail", ""), flush=True)
    print("%.0f s" % (time.time() - clock))


if __name__ == "__main__":
    main()
