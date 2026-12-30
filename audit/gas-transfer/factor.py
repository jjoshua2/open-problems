"""Fixed two-by-two BCC comparison. Split fourth-round amplitude and motion."""

import hashlib
import sys
import time
from pathlib import Path
import numpy as np
from engine import Engine
from states30 import here, load

SCALE = 1e6 / 64
LABELS = ["parent", "full", "amplitude", "move"]


def digest(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def scores(engine, p, x):
    e, l, s, lap, g = engine.energy(p, x)
    f = SCALE / (2 * engine.rs**2)
    return np.array([e * SCALE, l, -(lap + g) * f, g * f]).T, s


def recover(p, f, d, amplog, ampgrad):
    # log|A| = log|P| + log|F| - log|D|. T_lap + T_grad is linear
    # in log amplitude. All four local potentials are the same.
    g = SCALE * 0.5 * (ampgrad**2).sum(1)
    t = p[:, 2] + f[:, 2] - d[:, 2] + p[:, 3] + f[:, 3] - d[:, 3] - g
    return np.stack([p[:, 0] - p[:, 2] + t, amplog, t, g], 1)


def evaluate(rs, src, watch):
    I, m = load(rs)
    engines = {k: Engine(I, m[k], "double") for k in LABELS}
    steps, chains, seed = (256, 48, 1006401) if rs == 100 else (192, 32, 8064201)
    if rs == 80:
        saved = np.load(here.parent / "bcc64/test-fourth.npz", allow_pickle=False)
        with np.load(src, allow_pickle=False) as b:
            assert digest(b["x"][:, 1::2]) == str(saved["bank"])
            assert np.array_equal(b["rows"], np.load(here.parent / "bcc64/series.npz")["rows"])
    for i in range(0, steps, 32):
        part = Path(f"factor{rs}-{i:03}.npz")
        while True:
            if Path(src).exists():
                with np.load(src, allow_pickle=False) as b:
                    assert int(b["seed"]) == seed
                    sl = (slice(i, i + 32), slice(None) if rs == 100 else slice(1, None, 2))
                    if len(b["rows"]) >= i + 32:
                        x = b["x"][sl].reshape(-1, 192)
                        p = b["rows"][sl].reshape(-1, 5)[:, :4]
                        break
            if not watch:
                raise ValueError("incomplete bank")
            time.sleep(15)
        assert x.shape == (32 * chains, 192)
        if part.exists():
            with np.load(part, allow_pickle=False) as old:
                assert str(old["positions"]) == digest(x)
                np.testing.assert_array_equal(old["rows"][:, 0].reshape(-1, 4), p)
            continue
        begin = time.monotonic()
        pl, ps, *_ = engines["parent"].run(m["parent"], x)
        np.testing.assert_allclose(pl, p[:, 1], atol=1e-8, rtol=0)
        if rs == 80:
            f = saved["rows"][i : i + 32].reshape(-1, 4)
            fs = saved["phase"][i : i + 32].ravel() * ps
        else:
            f, fs = scores(engines["full"], m["full"], x)
        delta1 = time.monotonic()
        d, ds = scores(engines["move"], m["move"], x)
        delta2 = time.monotonic()
        al, sg, ag, _ = engines["amplitude"].run(m["amplitude"], x, 1)
        np.testing.assert_array_equal(sg, ps)
        np.testing.assert_array_equal(ds, fs)
        assert (abs(ds) == 1).all() and (abs(sg) == 1).all()
        gap = al - (p[:, 1] + f[:, 1] - d[:, 1])
        np.testing.assert_allclose(gap, 0, atol=1e-8, rtol=0)
        a = recover(p, f, d, al, ag)
        delta3 = time.monotonic()
        select = np.unique(
            np.r_[
                np.arange(0, len(x), len(x) // 12),
                np.argmax(abs(f[:, 0] - p[:, 0])),
                np.argmax(abs(gap)),
                np.argmax(abs(d[:, 0] - a[:, 0])),
            ]
        )
        direct, sg2 = scores(engines["amplitude"], m["amplitude"], x[select])
        np.testing.assert_array_equal(sg2, ps[select])
        errors = a[select] - direct
        np.testing.assert_allclose(errors, 0, atol=1e-5, rtol=0)
        data = np.stack([p, f, a, d], 1).reshape(32, chains, 4, 4).transpose(0, 2, 1, 3)
        assert np.isfinite(data).all()
        elapsed = np.diff([begin, delta1, delta2, delta3, time.monotonic()])
        np.savez_compressed(
            f"factor{rs}-{i:03}.tmp.npz",
            first=i,
            seed=seed,
            rs=rs,
            positions=digest(x),
            rows=data,
            phase=(fs * ps).astype("i1").reshape(32, chains),
            indices=select,
            errors=errors,
            max_log_gap=abs(gap).max(),
            seconds=elapsed,
        )
        Path(f"factor{rs}-{i:03}.tmp.npz").replace(part)
        print(rs, i + 32, np.round(elapsed, 2), abs(errors).max(), flush=True)


if __name__ == "__main__":
    evaluate(int(sys.argv[1]), sys.argv[2], "--watch" in sys.argv)
