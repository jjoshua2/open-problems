"""Retrospective test of one pooled set of starts, using verifier PR 28, c7e8c623."""

import hashlib
import json
import sys
import time
from pathlib import Path

import jax
import numpy as np
import state
from engine import Engine
from qrec_verify import continuum as ct
from qrec_verify import heg_crowding as h

I = {
    "model": "HEG2D",
    "lattice": "square",
    "n_sites": 113,
    "boundary": "P",
    "params": {"N_up": 113, "N_dn": 0, "rs": 75, "twist": "Gamma"},
}
SEED = 7511328
A = Path(__file__).resolve().parent


def digest(b):
    return hashlib.sha256(b).hexdigest()


def inputs(paths, cell):
    z = [np.load(path, allow_pickle=False) for path in paths]
    assert len(z) == 2
    for i, r in enumerate(z):
        assert r["seed"] == 7511301 + i and r["rows"].shape == (512, 7, 128)
        with np.load(A / ("ordered.npz" if i == 0 else "uniform.npz")) as old:
            np.testing.assert_array_equal(old["energies"], r["rows"][:, 0].T)
    x = np.vstack([r["x"] for r in z])
    logs = np.stack([r["rows"][:, 1] for r in z])
    assert x.shape == (256, 226) and np.isfinite(logs).all()
    ref = h.ordinary(logs, h.crowding(cell, x))
    last = logs[:, -1].ravel()
    pick = np.argsort(abs(last - ref["median_log_psi"]), kind="stable")[:128]
    np.savez_compressed(
        "hosts656.npz",
        x=x,
        last=last,
        pick=pick,
        ref=json.dumps(ref),
        logs_sha=digest(logs.tobytes()),
    )


def run(paths):
    t = time.monotonic()
    jax.config.update("jax_enable_x64", True)
    assert (
        digest((A / "params.npz").read_bytes())
        == "26f5951fb5878125e87f9bfe921059283b175880425cf7bb255ff948401bd2b8"
    )
    assert (
        digest(Path(state.__file__).read_bytes())
        == "8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c"
    )
    cell = ct.cell_from_instance(I)
    if paths:
        inputs(paths, cell)
    with np.load("hosts656.npz", allow_pickle=False) as data:
        x, last, pick = [data[k] for k in ("x", "last", "pick")]
        ref = json.loads(str(data["ref"]))
        info = {
            "logs_sha": str(data["logs_sha"]),
            "hosts_sha": digest(x.tobytes()),
            "ordered": int((pick < 128).sum()),
        }
    assert x.shape == (256, 226)
    np.testing.assert_array_equal(
        pick, np.argsort(abs(last - ref["median_log_psi"]), kind="stable")[:128]
    )
    p = dict(np.load(A / "params.npz", allow_pickle=False))
    eng = Engine(I, p, "double")
    apply = jax.jit(state.build(I))
    info.update(calls=0, checks=[])

    def fast(y):
        log = eng.run(p, y)[0]
        if not np.isfinite(log).all():
            raise ValueError("nonfinite compiled log amplitude")
        info["calls"] += 1
        if info["calls"] % 250 == 0:
            print(info["calls"], time.monotonic() - t, flush=True)
        return log

    def reference(y):
        # Fixed-size blocks also handle overlapping top-density and top-neighbor sets.
        z = np.resize(y, (16, y.shape[1]))
        sign, log = [np.asarray(a)[: len(y)] for a in apply(p, z)]
        la, sg, *_ = eng.run(p, y)
        np.testing.assert_array_equal(sg, sign)
        assert np.isfinite(log).all() and (abs(sg) == 1).all()
        gap = float(np.max(abs(la - log)))
        info["checks"].append(
            {
                "rows": len(y),
                "max_abs_log_error": gap,
                "mean_signed_log_error": float((la - log).mean()),
                "sign_mismatches": 0,
            }
        )
        print(info, flush=True)
        if gap > 1e-6:
            raise ValueError("packaged check failed")
        return log

    gap = fast(x) - last
    np.testing.assert_allclose(gap, 0, atol=1e-6, rtol=0)
    info["max_abs_recorded_gap"] = float(abs(gap).max())
    reference(x[::16])
    moves = h.moves_for(cell, 600 + 512 * 8)
    assert moves == h.moves_for(cell, 2300 + 600 + 512 * 8) == 1000
    result = h.clusters(
        cell, fast, x[pick], ref, seed=SEED, moves=moves, host=True, reference=reference
    )
    result["audit"] = info
    result["total_seconds"] = time.monotonic() - t
    Path("crowding656.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run(sys.argv[1:])
