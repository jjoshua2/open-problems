"""Post-fit stress test from recorded fourth-round samples using draft verifier #28."""

import hashlib
import json
import time
from pathlib import Path

import jax
import numpy as np
import state
from bank import Engine, I
from qrec_verify import continuum as ct
from qrec_verify import heg_crowding as h


def run():
    jax.config.update("jax_enable_x64", True)
    start = time.monotonic()
    assert hashlib.sha256(Path("fourth.npz").read_bytes()).hexdigest() == (
        "f4d7134bcd7d4e448fd8356d7ba6a77ec58dce7d50e103230312ab6bc58ad56d"
    )
    p = dict(np.load("fourth.npz", allow_pickle=False))
    eng, cell = Engine(I, p, "double"), ct.cell_from_instance(I)
    positions = np.load("configs.npz", allow_pickle=False)
    x, recorded = positions["x"], positions["logpsi"]
    series = np.concatenate([np.load(f"reverse-{i:03}.npz")["rows"] for i in range(0, 256, 64)])
    assert series.shape == (256, 64, 5) and x.shape == (128, 192)
    la, sg, *_ = eng.run(p, x)
    np.testing.assert_allclose(la, series[[58, 255], :, 1].ravel(), atol=1e-8, rtol=0)
    np.testing.assert_allclose(la, recorded.real, atol=1e-8, rtol=0)
    np.testing.assert_array_equal(sg, np.sign(np.cos(recorded.imag)))
    ref = h.ordinary(series[:, :, 1], h.crowding(cell, x))
    apply = jax.jit(state.build(I))
    checks = []

    def fast(y):
        value = eng.run(p, y)[0]
        if not np.isfinite(value).all():
            raise ValueError("Non-finite log amplitude")
        return value

    def reference(y):
        sign, log = map(np.asarray, apply(p, y))
        a, s, *_ = eng.run(p, y)
        np.testing.assert_array_equal(sign, s)
        np.testing.assert_allclose(log, a, atol=1e-6, rtol=0)
        assert (abs(s) == 1).all() and np.isfinite(log).all()
        checks.append(
            dict(
                n=len(y),
                max_log=float(abs(log - a).max()),
                mean_signed=float((a - log).mean()),
                phase_mismatches=0,
            )
        )
        return log

    moves = h.moves_for(cell, 1400 + 750 + 8 * 256)
    assert moves == 1000 and h.moves_for(cell, 750 + 8 * 256) == moves
    # Use all hosts, with each production chain appearing at both measurement times.
    result = h.clusters(
        cell, fast, x, ref, seed=8064228, moves=moves, host=True, reference=reference
    )
    result["total_seconds"] = time.monotonic() - start
    result["checks"] = checks
    Path("crowded.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
