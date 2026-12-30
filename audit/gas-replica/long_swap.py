"""Stress opposite spin starts. Optimizing D applies only to initialization."""

import hashlib
import json
from pathlib import Path
import numpy as np
from engine import Engine
from states30 import load
from prepare136 import validate
from mixed import initial, trace
from frozen import digest, base
from fccfit import save, now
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


def run():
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
    seed = 1363063
    rng = np.random.default_rng(seed)
    widths = np.r_[1.0, np.load(base / "fcc/fresh.npz")["warm"][:, 0]]
    t = now()
    x, h = trace(E, p, initial(E, rng, 8), rng, widths=widths, mix=True)
    y, labels, before, after = opposed(E.cell, x, rng)
    print("D", before, after, flush=True)
    save(
        "long-launch",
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
        fields = []
        pos = []
        ac = []
        times = []
        for i in range(first, first + 128):
            start = now()
            y, l, a, sw = step(E, p, y, widths[-1], rng, 8)
            f = measure(E, p, q, y, l)
            times.append(now() - start)
            pos.append(y.copy())
            ac.append([*a, sw[:, :, 5].mean()])
            fields.append(f)
        key = "long-warm" if first < 0 else f"long-{first:04d}"
        X = np.array(pos)
        np.save(key + "-positions.npy", X)
        save(
            key,
            seed=seed,
            first=first,
            fields=fields,
            accept=ac,
            seconds=times,
            positions=hashlib.sha256(X.tobytes()).hexdigest(),
        )
        print("cycles", first + 128, now() - t, flush=True)


if __name__ == "__main__":
    run()
