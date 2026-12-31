"""Spin-mixed parent chains with untrimmed paired energies."""

import sys

import hashlib
import json
from pathlib import Path
import numpy as np
from engine import Engine
from states30 import load
from prepare136 import validate
from mixed import initial, trace
from frozen import digest, base
from fccfit import save, now, score
from ratio_pilot import measure
from exchange import step
from spin_count import count


def opposed(cell, x, rng):
    ii, jj = np.triu_indices(136, 1)
    labels = np.tile(np.arange(136), (8, 1))
    y = x.reshape(8, 136, 3) / 30
    near = cell.nearest(y[:, ii] - y[:, jj], np)[1] < 4
    a = np.zeros((8, 136, 136), np.int64)
    a[:, ii, jj] = near
    a += a.swapaxes(1, 2).copy()
    k = np.arange(8)
    s = np.tile(np.where(np.arange(136) < 85, 1, -1), (8, 1))
    direction = np.r_[np.ones(4), -np.ones(4)]
    before = count(x, cell.box, cell.points, 85)
    for _ in range(512):
        u = rng.integers(85, size=8)
        v = rng.integers(85, 136, size=8)
        i, j = labels[k, u], labels[k, v]
        # Opposite endpoints stay opposite, so remove their shared edge.
        delta = 2 * (((a[k, i] - a[k, j]) * s).sum(1) + 2 * a[k, i, j])
        accept = direction * delta > 0
        m = k[accept]
        labels[m, u[m]], labels[m, v[m]] = j[m], i[m]
        s[m, i[m]], s[m, j[m]] = -1, 1
    z = x.reshape(8, 136, 3)[k[:, None], labels].reshape(8, 408)
    after = count(z, cell.box, cell.points, 85)
    np.testing.assert_array_equal(
        np.sort(labels, axis=1), np.tile(np.arange(136), (8, 1))
    )
    return z, labels, before, after


def run(seed):
    validate()
    I, m = load(30)
    p = m["parent"]
    q = dict(np.load("robust.npz"))
    E = Engine(I, p, "double")
    gate = json.loads(Path("native.json").read_text())
    assert (
        gate["passed"]
        and gate["binary"]
        == digest(E.lib._name)
        == json.loads(Path("probe.json").read_text())["binary"]
    )
    assert digest("robust.npz") == gate["trial"] == digest(base / "fcc/robust.npz")
    assert seed in (1363071, 1363072, 1363081, 1363082, 1363083, 1363084)
    stride = 4 if seed >= 1363081 else 8
    rng = np.random.default_rng(seed)
    widths = np.r_[1.0, np.load(base / "fcc/fresh.npz")["warm"][:, 0]]
    t = now()
    x, h = trace(E, p, initial(E, rng, 8), rng, widths=widths, mix=True)
    y, labels, before, after = opposed(E.cell, x, rng)
    print("D", before, after, flush=True)
    save(
        f"{seed}-launch",
        seed=seed,
        initial=x,
        changed=y,
        labels=labels,
        before=before,
        after=after,
        widths=widths,
        sha=gate["trial"],
        binary=gate["binary"],
        seconds=now() - t,
        **h,
    )
    for first in range(-128, 2048, 128):
        t0 = now()
        fields, pos, ac = [], [], []
        key = str(seed) + ("-warm" if first < 0 else f"-{first:04d}")
        for k in range(128):
            y, l, a, sw = step(E, p, y, widths[-1], rng, 8)
            fields.append(measure(E, p, q, y, l))
            pos.append(y.copy())
            ac.append([*a, sw[:, :, 5].mean()])
        X = np.stack(pos)
        F = np.stack(fields)
        np.save(key + "-positions.npy", X)
        d = count(X, E.cell.box, E.cell.points, 85)
        data = dict(
            seed=seed,
            first=first,
            binary=gate["binary"],
            fields=F,
            d=d,
            accept=ac,
            mutation=now() - t0,
            positions=hashlib.sha256(X.tobytes()).hexdigest(),
            rng=json.dumps(rng.bit_generator.state),
        )
        if first >= 0:
            z = X[stride - 1 :: stride].reshape(-1, 408)
            rows = np.stack([score(E, w, z, chains=8) for w in (p, q)])
            for ix in range(2):
                np.testing.assert_allclose(
                    rows[ix, :, :, 1:3],
                    F[stride - 1 :: stride, :, 2 * ix : 2 * ix + 2],
                    atol=1e-7,
                    rtol=0,
                )
            data["rows"] = rows
        save(key, **data, seconds=now() - t0)
        print("saved", key, now() - t0, flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]))
