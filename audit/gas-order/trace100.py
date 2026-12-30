"""Longer BCC pilot. Keep order on every block and both energies every fourth."""

import hashlib
import time
from pathlib import Path
import numpy as np
from engine import Engine
from factor import scores
from states30 import load
from start import lattice_of
from reverse100 import digest
from draw100 import check


def simulate(*, seed=1006411, half=12, blocks=1024):
    assert half > 1 and blocks > 0 and blocks % 64 == 0
    check()
    assert hashlib.sha256(Path("joint.npz").read_bytes()).hexdigest() == digest
    I, m = load(100)
    p = m["parent"]
    q = dict(np.load("joint.npz"))
    E = Engine(I, q, "double")
    P = Engine(I, p, "double")
    binary = hashlib.sha256(Path(E.lib._name).read_bytes()).hexdigest()
    assert binary == "1b294ce234eda34cae2d396df05f35015cc9b5c16b8ba23040e35295fd2abc8f"
    rng = np.random.default_rng(seed)
    z = rng.normal(size=(half, 64, 3)) * 0.8 / 100**0.25 + lattice_of(I)[1]
    u = rng.random(size=(half, 64, 3)) * E.cell.box
    x = 100 * np.concatenate([z, u]).reshape(2 * half, 192)

    def step(x, tau, k, d):
        return E.sample(q, x, tau, k, rng.integers(2**62), drift=d)

    def order(x):
        r = (x.reshape(-1, 64, 3) / 100) @ q["order"][:, :3].T
        return (abs(np.exp(1j * r).mean(1)) ** 2).mean(1)

    t = time.monotonic()
    warm = [order(x)]
    widths = []
    width = 12.0
    for _ in range(28):
        x[half:], _, ac = step(x[half:], width**2, 50, 0)
        width *= np.exp(ac - 0.45)
        widths.append([width, ac])
        warm.append(order(x))
    tau = 0.05 * 100**1.5 / 4
    for _ in range(50):
        x, _, ac = step(x, tau, 10, 1)
        tau *= np.exp(ac - 0.6)
        x, _, _ = step(x, tau / 8, 5, 0)
        widths.append([tau, ac])
        warm.append(order(x))
    burn = time.monotonic() - t
    print("warm", burn, tau, np.array(warm)[-1].reshape(2, half).mean(1), flush=True)
    ql = []
    acc = []
    rows = []
    signs = []
    pos = []
    for k in range(1, blocks + 1):
        x, _, a = step(x, tau, 4, 1)
        x, l, b = step(x, tau / 8, 4, 0)
        ql.append(np.stack([order(x), l], -1))
        acc.append([a, b])
        if k % 4 == 0:
            r, s = scores(E, q, x)
            h, v = scores(P, p, x)
            np.testing.assert_allclose(l, r[:, 1], atol=1e-7, rtol=0)
            assert (
                np.isfinite([r, h]).all()
                and (abs(s) == 1).all()
                and (abs(v) == 1).all()
            )
            rows.append(np.stack([r, h]))
            signs.append(s * v)
            pos.append(x.copy())
        if k % 64 == 0:
            X = np.stack(pos)
            np.savez("positions.npz", x=X)
            np.savez_compressed(
                "pilot.tmp.npz",
                seed=seed,
                sha=digest,
                binary=binary,
                warm=warm,
                widths=widths,
                tau=tau,
                ql=ql,
                accept=acc,
                rows=rows,
                signs=signs,
                burn=burn,
                seconds=time.monotonic() - t,
                positions=hashlib.sha256(X.tobytes()).hexdigest(),
            )
            Path("pilot.tmp.npz").replace("pilot.npz")
            print(
                "completed",
                k,
                np.array(ql)[-64:, :, 0].reshape(64, 2, half).mean((0, 2)),
                time.monotonic() - t,
                flush=True,
            )


if __name__ == "__main__":
    simulate()
