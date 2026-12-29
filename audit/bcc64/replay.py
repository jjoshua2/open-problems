"""Score the frozen arms on the odd chains only, preserving every observation."""

import hashlib
import time

import numpy as np
from bank import Engine, I, P


def run():
    data = np.load("fit.npz")
    assert data["seed"] == 8064201 and data["rows"].shape == (192, 64, 5)
    x = data["x"][:, 1::2].reshape(-1, 192)
    p0 = data["rows"][:, 1::2]
    l0, s0, _, _ = Engine(I, P, "double").run(P, x)
    np.testing.assert_allclose(l0, p0[:, :, 1].ravel(), rtol=0, atol=1e-8)
    assert (abs(s0) == 1).all()
    for name in ("order", "fourth", "control"):
        t = time.monotonic()
        p = dict(np.load(name + ".npz", allow_pickle=False))
        E = Engine(I, p, "double")
        rows = []
        for y in np.array_split(x, 24):
            e, l, s, lap, g = E.energy(p, y)
            rows.append(
                np.stack(
                    [
                        e * 1e6 / 64,
                        l,
                        s,
                        -(lap + g) * 1e6 / (2 * 64 * 80**2),
                        g * 1e6 / (2 * 64 * 80**2),
                    ],
                    1,
                )
            )
            if len(rows) % 6 == 0:
                print(name, len(rows), time.monotonic() - t, flush=True)
        r = np.concatenate(rows).reshape(*p0.shape)
        assert np.isfinite(r).all() and (abs(r[:, :, 2]) == 1).all()
        np.savez_compressed(
            "test-" + name + ".npz",
            rows=r[:, :, [0, 1, 3, 4]],
            phase=r[:, :, 2].astype("i1") * s0.reshape(192, 32).astype("i1"),
            seconds=time.monotonic() - t,
            bank=hashlib.sha256(x.tobytes()).hexdigest(),
        )


if __name__ == "__main__":
    run()
