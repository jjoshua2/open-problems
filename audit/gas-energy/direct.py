"""Fixed direct BCC runs and a cross-score on every fourth direct row."""

import sys

import hashlib
import json
from pathlib import Path
from time import monotonic
import numpy as np
from draw100 import check
from engine import Engine
from factor import scores
from start import lattice_of
from states30 import load
from frozen import digest


def order(p, x):
    y = x.reshape(-1, 64, 3) / 100
    return (abs(np.exp(1j * (y @ p["order"][:, :3].T)).mean(1)) ** 2).mean(1)


def run(seed):
    assert seed in (1006441, 1006442)
    check()
    state = digest("joint.npz")
    assert state == "27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2"
    I, m = load(100)
    p = m["parent"]
    q = dict(np.load("joint.npz"))
    if seed == 1006442:
        p, q = q, p
    E = Engine(I, p, "double")
    Q = Engine(I, q, "double")
    binary = digest(E.lib._name)
    gate = json.loads(Path("native.json").read_text())
    assert gate["passed"] and gate["binary"] == binary == digest(Q.lib._name)
    t = monotonic()
    rng = np.random.default_rng(seed)
    z = rng.normal(size=(32, 64, 3)) * 0.8 / 100**0.25 + lattice_of(I)[1]
    u = rng.random((32, 64, 3)) * E.cell.box
    x = 100 * np.concatenate([z, u]).reshape(64, 192)

    def step(x, tau, k, drift):
        y, l, a = E.sample(p, x, tau, k, rng.integers(2**62), drift=drift)
        assert np.isfinite(y).all() and np.isfinite(l).all()
        return y, l, a

    warm = [order(p, x)]
    widths = []
    width = 12.0
    for _ in range(28):
        x[32:], _, a = step(x[32:], width**2, 50, 0)
        width *= np.exp(a - 0.45)
        widths.append([width, a])
        warm.append(order(p, x))
    tau = 0.05 * 100**1.5 / 4
    for _ in range(50):
        x, _, a = step(x, tau, 10, 1)
        tau *= np.exp(a - 0.6)
        x, _, _ = step(x, tau / 8, 5, 0)
        widths.append([tau, a])
        warm.append(order(p, x))
    prefix = str(seed)
    burn = monotonic() - t
    np.savez_compressed(
        prefix + "-warm.npz",
        seed=seed,
        sha=state,
        binary=binary,
        warm=warm,
        widths=widths,
        tau=tau,
        burn=burn,
    )
    print("warm", seed, burn, tau, flush=True)
    for first in range(0, 4096, 256):
        begin = monotonic()
        pos, rows, other, signs, ql, acc = [], [], [], [], [], []
        for k in range(first + 1, first + 257):
            x, _, a = step(x, tau, 4, 1)
            x, l, b = step(x, tau / 8, 4, 0)
            acc.append([a, b])
            ql.append(np.stack([order(p, x), l], -1))
            if k % 2 == 0:
                r, s = scores(E, p, x)
                np.testing.assert_allclose(l, r[:, 1], atol=1e-7, rtol=0)
                assert np.isfinite(r).all() and (abs(s) == 1).all()
                pos.append(x.copy())
                rows.append(r)
                if k % 8 == 0:
                    u, h = scores(Q, q, x)
                    assert np.isfinite(u).all() and (abs(h) == 1).all()
                    other.append(u)
                    signs.append(h * s)
            if k % 64 == 0:
                print(seed, k, monotonic() - begin, flush=True)
        key = f"{seed}-{first:04d}"
        X = np.stack(pos)
        np.save(key + "-positions.npy", X)
        np.savez_compressed(
            key + ".npz",
            seed=seed,
            first=first,
            binary=binary,
            rows=rows,
            other=other,
            signs=signs,
            ql=ql,
            accept=acc,
            positions=hashlib.sha256(X.tobytes()).hexdigest(),
            seconds=monotonic() - begin,
            rng=json.dumps(rng.bit_generator.state),
        )


if __name__ == "__main__":
    run(int(sys.argv[1]))
