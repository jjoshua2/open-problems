"""Full HMC refresh and signed translation estimates with a bounded score test."""

import argparse
import resource
import time
from itertools import product
from pathlib import Path

from plane import Plane, np, out
from run import meanerr, stats


def leap(s, x, v, z, step, leaps):
    def kick(z):
        v = step * z[:, 5:]
        return v if s.original else np.clip(v, -1.5, 1.5)

    dx = step[:, :, None] if np.ndim(step) else step
    v = v + kick(z)
    for i in range(leaps):
        x = x + dx * v.reshape(x.shape)
        z = s.ev(x)
        v = v + (1 if i == leaps - 1 else 2) * kick(z)
    return x, -v, z


def sample(s, seed, chains, burn, count, step, leaps, jitter=0.0):
    assert 0 <= jitter < 1
    rng = np.random.Generator(
        np.random.PCG64DXSM(seed) if jitter else np.random.Philox(seed)
    )

    def interval():
        # Exogenous, independent of the endpoints. Each trajectory uses
        # one constant step per chain for all drifts and both half kicks.
        if jitter:
            return step * rng.uniform(1 - jitter, 1 + jitter, (chains, 1))
        return step

    if hasattr(s, "start"):
        x = s.start(rng, chains)
    else:
        x = (
            s.site
            + rng.normal(size=(chains, s.n, 2))
            * np.where(np.arange(chains) % 2, 0.115, 0.34)[:, None, None]
        )
    if s.pure:
        x[::2] = s.redraw(x[::2], rng)[0]
    z = s.ev(x)
    t = rng.normal(size=z[:, 5:].shape)
    h = interval()
    l = leap(s, x, t, z, h, leaps)
    xr, tr, _ = leap(s, *l, h, leaps)
    rev = max(abs(xr - x).max(), abs(tr - t).max())
    assert rev < 1.0e-6, rev
    rates = np.zeros((3, 2))
    bank = []
    for i in range(-burn, count):
        v = rng.normal(size=z[:, 5:].shape)
        y, r, u = leap(s, x, v, z, interval(), leaps)
        lr = 0.5 * ((v - r) * (v + r)).sum(1)

        def accept(mode):
            hit = np.log(rng.uniform(size=chains)) < 2 * (u[:, 0] - z[:, 0]) + lr
            x[hit] = y[hit]
            z[hit] = u[hit]
            if i >= 0:
                rates[mode] += [hit.sum(), chains]

        accept(0)
        if getattr(s, "up", s.n) < s.n:
            y = x.copy()
            j = np.arange(len(x))
            a = rng.integers(s.up, size=chains)
            b = rng.integers(s.up, s.n, size=chains)
            y[j, a], y[j, b] = x[j, b], x[j, a]
            u = s.ev(y)
            lr = 0.0
            accept(2)
        if s.pure:
            if i % 7 == 1:
                y = x.copy()
                j = np.arange(len(x))
                a = rng.integers(s.m, size=chains)
                b = rng.integers(s.m, size=chains) + s.m
                y[j, a], y[j, b] = x[j, b], x[j, a]
                lr = 0.0
                mode = 2
            else:
                y, lr = s.redraw(x, rng)
                mode = 1
            u = s.ev(y)
            accept(mode)
        if i >= 0:
            bank.append(x.copy())
    return np.stack(bank, 1), rates[:, 0] / rates[:, 1].clip(1), rev


def bounded(s, x, z, h=2.0e-5):
    # div(g H)+2 H|g|^2 vanishes on average under pinned squared amplitude.
    # H=(1+|g|^2/c)^-1 suppresses the nodal pole. Estimate directional Hessian
    # along g/|g| from two gradients. Preserve the raw residual separately.
    g = z[:, 5:]
    q = (g * g).sum(1)
    v = g / np.sqrt(q[:, None])
    delta = h * v.reshape(x.shape)
    a = s.ev(x + delta)
    b = s.ev(x - delta)
    curv = ((a[:, 5:] - b[:, 5:]) * v).sum(1) / (2 * h)
    c = 5 * s.n
    H = 1 / (1 + q / c)
    result = -s.K * H * (z[:, 2] + 2 * q - 2 * (1 - H) * curv)
    return result, (a[:, 1] != b[:, 1])


def project(s, bank, seed):
    X = bank.reshape(-1, s.n, 2)
    rng = np.random.Generator(np.random.Philox(seed))
    sigma = np.sqrt(2 / (s.n * s.p[0]))
    cell = s.cell
    t = rng.normal(size=(len(X), 2)) * sigma @ np.linalg.inv(cell)
    t -= np.rint(t)
    mask = rng.random(len(X)) < 0.03
    t[mask] = rng.uniform(-0.5, 0.5, size=(mask.sum(), 2))
    shifts = t @ cell
    prob = sum(
        np.exp(-0.5 * ((shifts + j @ cell) ** 2).sum(1) / sigma**2)
        for j in np.array(list(product(range(-3, 4), repeat=2)))
    )
    prob = 0.97 * prob + 0.03 * (2 * np.pi * sigma**2) / np.linalg.det(cell)
    anchor = rng.choice([-1, 0, 1], len(X), p=[0.04, 0.92, 0.04])
    if s.domain:
        # Tile the larger spin cell by charge primitives. Endpoint proposals
        # dominate off-center shifts where a midpoint can miss both lobes.
        m = len(s.reps)
        r = np.minimum(np.arange(m), m - np.arange(m))
        mass = 1 / (1.0 + r[1:] ** 2)
        mass = np.r_[0.70, 0.30 * (0.4 / (m - 1) + 0.6 * mass / mass.sum())]
        code = rng.choice(m, len(X), p=mass)
        shifts += s.reps[code]
        prob *= mass[code]
        center = np.where(code, 0.06, 0.92)
        anchor[code != 0] = rng.choice(
            [-1, 0, 1], np.count_nonzero(code), p=[0.47, 0.06, 0.47]
        )
    batches = []
    error = 0.0
    hits = 0
    fd = 0.0
    for i in range(0, len(X), 512):
        sl = slice(i, i + 512)
        x = X[sl]
        u = shifts[sl, None, :] / 2
        j = anchor[sl]
        z = s.ev(x, 2)
        # Evaluate only missing endpoints, always with full quadrature.
        l = z.copy()
        r = z.copy()
        a = j != -1
        b = j != 1
        l[a] = s.ev(x[a] - (1 + j[a, None, None]) * u[a], 1)
        r[b] = s.ev(x[b] + (1 - j[b, None, None]) * u[b], 1)
        c = z[:, 0].copy()
        a = j != 0
        if a.any():
            c[a] = s.ev(x[a] - j[a, None, None] * u[a])[:, 0]
        if i == 0:
            f = s.ev(x)
            assert (z[:, 1] == f[:, 1]).all()
            error = max(
                abs(f[:, 0] - z[:, 0]).max(),
                (abs(f[:, 5:] - z[:, 5:]) / (1 + abs(z[:, 5:]))).max(),
            )
            assert error < 1e-6, error
        cm = center[sl] if s.domain else 0.92
        side = (1 - cm) / 2 if s.domain else 0.04
        den = np.logaddexp(
            np.log(cm) + 2 * c, np.log(side) + np.logaddexp(2 * l[:, 0], 2 * r[:, 0])
        )
        w = l[:, 1] * r[:, 1] * np.exp(l[:, 0] + r[:, 0] - den) / prob[sl]
        T = 0.5 * (s.kinetic(l) + s.kinetic(r))
        other = s.K * (l[:, 5:] * r[:, 5:]).sum(1)
        pin = s.kinetic(z)
        bal = pin - s.K * (z[:, 5:] ** 2).sum(1)
        bound, bad = bounded(s, x, z)
        if i == 0:
            fd = abs(bound[:32] - bounded(s, x[:32], z[:32], 1.0e-5)[0]).max()
        hits += bad.sum()
        k = s.colors(x)[1]
        batches.append(
            np.c_[w, T + z[:, 4], T, T - other, pin + z[:, 4], bal, z[:, 3], k, bound]
        )
    y = np.vstack(batches).reshape(*bank.shape[:2], -1)
    assert np.isfinite(y).all()
    checks = dict(fast=error, fd=fd, signFlips=hits)
    if s.domain:
        c = code.reshape(y.shape[:2])
        w = y[:, :, 0]
        e = y[:, :, 1]

        def ratio(z):
            a = z.sum(1)
            b = w.sum(1)
            v = (a.sum() - a) / (b.sum() - b)
            return [a.sum() / b.sum(), v.std() * np.sqrt(len(a) - 1)]

        ee = (e * w).sum() / w.sum()
        checks["cosets"] = dict(
            pattern=s.domain,
            q=s.domainQ,
            mass=mass,
            count=np.bincount(code, minlength=m),
            norm=[ratio(w * (c == i)) for i in range(m)],
            centeredEnergy=[ratio(w * (c == i) * (e - ee)) for i in range(m)],
            offcenter=ratio(w * (c != 0)),
            energyOffcenter=ratio(w * (c != 0) * (e - ee)),
        )
    return y[:, :, :8], y[:, :, 8], checks


def run(a):
    name = a.name
    s = Plane(a.n, a.tw, a.spin, a.fit, not a.slow, a.rs)
    s.original = a.original
    start = time.monotonic()
    if a.mala:
        assert not a.jitter
        x, acc = s.draw(a.seed, a.chains, a.burn, a.count, a.leaps, a.step)
        rev = None
    else:
        x, acc, rev = sample(
            s, a.seed, a.chains, a.burn, a.count, a.step, a.leaps, a.jitter
        )
    draw = time.monotonic() - start
    print(name, "draw", draw, acc, flush=True)
    rows, b, checks = project(s, x, a.seed + 5000000)
    elapsed = time.monotonic() - start
    d = stats(rows, elapsed, s.m)
    q = b.mean(1)
    d.update({k: v for k, v in vars(a).items() if k != "chains"})
    d["chainCount"] = a.chains
    d["changes"] = (np.diff(rows[:, :, 4], axis=1) != 0).sum(1)
    d["valid"] = bool(d["changes"].min() > 0)
    d.update(
        accept=acc,
        rev=rev,
        seconds=elapsed,
        draw=draw,
        checks=checks,
        bound=meanerr(q),
        boundStarts=meanerr(q[::2] - q[1::2]),
        boundTime=meanerr(np.subtract(*np.split(b, 2, 1)).mean(1)),
        tailBalance=np.quantile(abs(rows[:, :, 5]), [0.99, 0.999, 1.0]),
        p=s.p,
        peakKiB=resource.getrusage(0).ru_maxrss,
    )
    path = Path("work/day/" + name + ".npz")
    with path.with_suffix(".tmp").open("wb") as f:
        np.savez(f, x=x, rows=rows, bound=b)
    path.with_suffix(".tmp").replace(path)
    out(name, d)
    if not d["valid"]:
        raise RuntimeError("Immobile chain in " + name)
    print(
        name,
        d["E"],
        d["balance"],
        d["bound"],
        d["energy"],
        round(elapsed, 2),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("name")
    p.add_argument("seed", type=int)
    p.add_argument("n", type=int)
    for k, d in dict(tw=0, count=512, burn=500, chains=16, leaps=5, rs=32).items():
        p.add_argument("--" + k, default=d, type=int)
    p.add_argument("--step", type=float, default=0.124)
    p.add_argument("--jitter", type=float, default=0.0)
    p.add_argument("--spin", default="pure")
    p.add_argument("--fit")
    p.add_argument("--original", action="store_true")
    p.add_argument("--slow", action="store_true")
    p.add_argument("--mala", action="store_true")
    run(p.parse_args())
