"""Standalone HEG reference experiment. Read a frozen case, write results in a new file."""
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np


def sweep(directory, path):
    import jax
    import jax.numpy as jnp
    from qrec_verify import continuum as C, external as EX

    inst = json.loads((directory / "instance.json").read_text())
    state = EX.load_state("jax:" + str(directory / "state.py") + ":build",
                          str(directory / "params.npz"), inst)
    cell = C.cell_from_instance(inst)
    h = C.fd_step(cell)
    lp = C.logpsi_fn(state.model, state.variables)
    with np.load(directory / "checks/compare-evaluators.npz", allow_pickle=False) as data:
        points, target = data["x"], data["kinetic"]

    @jax.jit
    def fd(x, delta):
        base = lp(x)

        def body(j, acc):
            dx = jnp.zeros_like(x).at[:, j].set(delta)
            return acc + jnp.expm1(lp(x + dx) - base) + jnp.expm1(lp(x - dx) - base)

        zero = jnp.zeros(len(x), jnp.complex128)
        return -.5 * jax.lax.fori_loop(0, x.shape[1], body, zero) / delta**2

    out = {"ref": target}
    try:
        for scale in [1, 4, 8]:
            t0 = time.perf_counter()
            out[str(scale)] = np.concatenate([np.asarray(fd(jnp.asarray(points[i:i+4]), scale*h))
                                               for i in range(0, len(points), 4)])
            print(scale, time.perf_counter() - t0, flush=True)
    finally:
        state.close()
    np.savez(path, **out)


def parity(path):
    from qrec_verify import continuum as C
    import jax.numpy as jnp

    class Waves:
        def apply(self, variables, x):
            return jnp.cos(x / 3).sum(axis=1)*.07 + .003j*jnp.sin(x*.01).sum(axis=1)

    cases = [(2, "square", "all", "revrev", 1325, 8, 1),
             (3, "fcc", "one", "fdpsi", 8951, 11, 2)]
    out = {}
    for k, (dim, lattice, moves, method, seed, block, workers) in enumerate(cases):
        cell = C.make_cell(dim, lattice, 3, 2, 10.)
        data = C.collect(Waves(), {}, cell, seed=seed, n_chains=8, n_burn=50, thin=5,
                         block=block, min_samples=829, chunk=9, heg_workers=workers,
                         method=method, moves=moves, max_seconds=600, log=lambda *_: None)
        assert data["stop"] == "budget"
        for key, v in data.items():
            if isinstance(v, np.ndarray):
                out[str(k)+key] = v
            elif key in ("step", "n_burn", "repeat_check", "imag_max", "stop"):
                out[str(k)+key] = str(v)
    np.savez(path, **out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verifier", type=Path, help="root of the pinned verifier checkout")
    parser.add_argument("output", type=Path, help="new .npz file")
    parser.add_argument("--case", type=Path, help="optional frozen entry directory, defaults to small parity test")
    args = parser.parse_args()
    if args.output.suffix != ".npz" or args.output.exists():
        parser.error("use a new .npz file")
    sys.path.insert(0, str(args.verifier.resolve()))
    import jax
    jax.config.update("jax_enable_x64", True)
    if args.case:
        sweep(args.case.resolve(), args.output)
    else:
        parity(args.output)
