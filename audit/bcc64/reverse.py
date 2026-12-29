"""Replay #431 on the fresh fourth-round trajectories. Preserve each complete interval."""

import hashlib
import sys
import time
from pathlib import Path

import numpy as np

BLOCK = 64


def digest(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def score(watch):
    from bank import Engine, I, P

    with np.load("fourth.npz", allow_pickle=False) as f:
        q = dict(f)
    trial, frozen = Engine(I, q, "double"), Engine(I, P, "double")
    for i in range(0, 256, BLOCK):
        dst = Path(f"reverse-{i:03}.npz")
        while True:
            if Path("confirm.npz").exists():
                with np.load("confirm.npz", allow_pickle=False) as f:
                    assert int(f["seed"]) == 8064202
                    if len(f["rows"]) >= i + BLOCK:
                        sl = slice(i, i + BLOCK)
                        x, rows = f["x"][sl], f["rows"][sl]
                        assert x.shape == (BLOCK, 64, 192)
                        info = {k: f[k] for k in ["seed", "tau", "seconds", "warm"]}
                        info["accept"] = f["accept"][sl]
                        break
            if not watch:
                raise ValueError("Incomplete confirmation series")
            time.sleep(15)
        if dst.exists():
            with np.load(dst, allow_pickle=False) as old:
                assert digest(x) == str(old["positions_sha256"])
                np.testing.assert_array_equal(old["rows"], rows)
                assert (
                    str(old["weights"])
                    == hashlib.sha256(Path("fourth.npz").read_bytes()).hexdigest()
                )
            continue
        start = time.monotonic()
        v = x.reshape(-1, 192)
        lq, sq, *_ = trial.run(q, v)
        np.testing.assert_allclose(lq, rows[:, :, 1].ravel(), rtol=0, atol=1e-8)
        e, l, s, lap, g = frozen.energy(P, v)
        assert (abs(sq) == 1).all() and (abs(s) == 1).all()
        k = 1e6 / 64
        p = np.stack([e * k, l, -k * (lap + g) / (2 * 80**2), k * g / (2 * 80**2)], 1)
        assert np.isfinite(p).all()
        np.savez_compressed(
            "reverse.tmp.npz",
            first=i,
            positions_sha256=digest(x),
            weights=hashlib.sha256(Path("fourth.npz").read_bytes()).hexdigest(),
            rows=rows,
            original=p.reshape(BLOCK, 64, 4),
            phase=(sq * s).astype("i1").reshape(BLOCK, 64),
            replay_seconds=time.monotonic() - start,
            **info,
        )
        Path("reverse.tmp.npz").replace(dst)
        print(dst, time.monotonic() - start, flush=True)


if __name__ == "__main__":
    score("--watch" in sys.argv)
