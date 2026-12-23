"""Independent HMC-like one-step Langevin and label sampler for the torch oracle."""

import math
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
from oracle import L, ev, projected, sites

choose = np.log([float(math.comb(27, j)) for j in range(28)])


def rank(x):
    v = np.cos(x * 6 * np.pi / L).sum(2)
    a = np.argsort(v, axis=1)
    return a, (a[:, :27] < 27).sum(1)


def redraw(x, rng):
    a, k = rank(x)
    new = rng.integers(28, size=len(x))
    key = rng.random(a.shape)
    # low cosine: B, exactly new up. High cosine: A, 27-new up.
    sel = np.c_[
        key[:, :27].argsort(1) < new[:, None], key[:, 27:].argsort(1) >= (new[:, None])
    ]
    perm = np.take_along_axis(a, np.argsort(~sel, axis=1, kind="stable"), axis=1)
    y = x[np.arange(len(x))[:, None], perm]
    assert np.array_equal(new, rank(y)[1])
    return y, 2 * (choose[new] - choose[k])


def run(name, seed, burn, count, stride=5):
    path = Path(f"work/day/{name}-{seed}.npz")
    if path.exists():
        with np.load(path) as old:
            assert old["spec"].tolist() == [seed, burn, count, stride]
        return
    tic = time.monotonic()
    B = 4
    rng = np.random.Generator(np.random.Philox(seed))
    shift = np.random.Generator(np.random.Philox(seed + 10000000))
    x = (
        sites
        + rng.normal(size=(B, 54, 3)) * np.array([0.1, 0.32, 0.32, 0.1])[:, None, None]
    )
    x[1:3] = redraw(x[1:3], rng)[0]
    step = np.array([0.128, 0.128, 0.148, 0.148])[:, None, None]
    u, _, g = ev(x)
    rates = np.zeros((B, 3, 2))
    bank = []
    k = []
    samples = []
    for i in range(-burn, stride * count):
        mode = 1 if i % 4 == 0 else 2 if i % 19 == 0 else 0
        if mode == 1:
            y, lr = redraw(x, rng)
        elif mode == 2:
            y = x.copy()
            a = rng.integers(0, 27, B)
            b = rng.integers(27, 54, B)
            j = np.arange(B)
            y[j, a], y[j, b] = x[j, b], x[j, a]
            lr = 0.0
        else:
            e = rng.normal(size=x.shape)
            d = step * np.tanh(step * g / 2) * 2 + step * e
            y = x + d
        v, _, gy = ev(y)
        if mode == 0:
            r = d / step + 2 * np.tanh(step * gy / 2)
            lr = (e * e - r * r).sum((1, 2)) * 0.5
        accept = np.log(rng.uniform(size=B)) < 2 * (v - u) + lr
        x[accept] = y[accept]
        u[accept] = v[accept]
        g[accept] = gy[accept]
        if i >= 0:
            rates[:, mode, 0] += accept
            rates[:, mode, 1] += 1
            if (i + 1) % stride == 0:
                bank.append(x.copy())
                k.append(rank(x)[1])
                if len(bank) % 8 == 0:
                    flat = np.stack(bank[-8:]).reshape(-1, 54, 3)
                    for lo in range(0, len(flat), 8):
                        samples.append(projected(flat[lo : lo + 8], shift))
        if i % 1000 == 0 and seed % 100 == 0:
            print(name, seed, i, round(time.monotonic() - tic, 1), flush=True)
    y = np.concatenate(samples).reshape(count, B, -1).transpose(1, 0, 2)
    assert np.isfinite(y).all()
    elapsed = time.monotonic() - tic
    with path.with_suffix(".tmp").open("wb") as f:
        np.savez(
            f,
            x=np.stack(bank, axis=1),
            y=y,
            k=np.stack(k, axis=1),
            spec=[seed, burn, count, stride],
            seconds=elapsed,
            accept=rates[:, :, 0] / rates[:, :, 1],
            rss=resource.getrusage(0).ru_maxrss,
        )
    path.with_suffix(".tmp").replace(path)
    print(
        name,
        seed,
        round(elapsed, 1),
        round(np.average(y[:, :, 1], weights=y[:, :, 0]), 3),
        flush=True,
    )


def launch(name, start, burn, count, nworkers):
    assert count % 8 == 0 and nworkers <= 14
    children = []
    for i in range(nworkers):
        pid = os.fork()
        if pid == 0:
            run(name, start + i, burn, count)
            os._exit(0)
        children.append(pid)
    errors = [os.waitpid(pid, 0)[1] for pid in children]
    assert not any(errors), errors


if __name__ == "__main__":
    launch(sys.argv[1], *map(int, sys.argv[2:]))
