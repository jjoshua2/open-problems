"""One untrimmed, fixed-ridge linear refit on disjoint strict-double FCC banks."""

import hashlib
import json
import time
from pathlib import Path

import numpy as np
from engine import Engine
from states30 import load
from fcc_report import control, solve, report


def now():
    return time.monotonic()


def save(name, **kw):
    np.savez_compressed(name + ".tmp.npz", **kw)
    Path(name + ".tmp.npz").replace(name + ".npz")


def draw(E, p, seed, count, t0, *, chains=16):
    rng = np.random.default_rng(seed)
    x = (rng.random((chains, 136, 3)) * E.cell.box * 30).reshape(chains, -1)
    tau = 1.0
    warm = []

    def step(x, width, drift):
        return E.sample(p, x, width, 10, rng.integers(2**62), drift=drift)

    for i in range(20):
        x, _, a = step(x, tau, 1)
        tau *= np.exp(a - 0.6)
        warm.append([tau, a])
        if (i + 1) % 5 == 0:
            print(seed, "warm", i + 1, tau, a, int(now() - t0), flush=True)
    rows = []
    accept = []
    for i in range(count):
        x, _, a = step(x, tau, 1)
        x, _, b = step(x, tau / 8, 0)
        rows.append(x.copy())
        accept.append([a, b])
        if i == 0 or (i + 1) % 8 == 0:
            print(seed, "draw", i + 1, a, b, int(now() - t0), flush=True)
    x = np.stack(rows)
    return x.reshape(-1, 408), dict(
        seed=seed, positions=hashlib.sha256(x.tobytes()).hexdigest(), warm=warm, accept=accept
    )


def score(E, p, x, *, chains=16):
    e, l, s, lap, g = E.energy(p, x)
    c = 1e6 / 136
    r = np.stack([c * e, l, s, -(lap + g) * c / (2 * 30**2), g * c / (2 * 30**2)], axis=-1)
    assert np.isfinite(r).all() and (abs(s) == 1).all()
    return r.reshape(-1, chains, 5)


def fit(E, p, x, t0, meta):
    q = p["cq"]
    assert q.size == 12
    e, l, s, *_ = E.energy(p, x)
    log, sg, _, o = E.run(p, x, 2)
    np.testing.assert_allclose(log, l, atol=1e-7, rtol=0)
    np.testing.assert_array_equal(sg, s)
    O = o[:, E.where["cq"]]
    P = np.column_stack([np.ones(len(x)), O])
    H = np.zeros_like(P)
    H[:, 0] = e
    errors = []
    for j, col in enumerate(O.T):
        delta = 1 / max(1e-9, 10 * np.median(abs(col)))
        step = np.zeros_like(q)
        step.flat[j] = delta
        h, u, t, *_ = E.energy({**p, "cq": q + step}, x)
        r = s * t * np.exp(u - l)
        assert (abs(s) == 1).all() and (abs(t) == 1).all()
        err = r - 1 - delta * col
        np.testing.assert_allclose(err, 0, atol=1e-7, rtol=0)
        H[:, j + 1] = (h * r - e) / delta
        errors.append([delta, abs(err).max()])
        print("basis", j + 1, errors[-1], int(now() - t0), flush=True)
    for a in P, H:
        a[:, 0] -= a[:, 1:] @ q.ravel()
    v = solve(P, H, q.ravel())
    new = {**p, "cq": v[1:].reshape(q.shape)}
    ratio = P @ v
    idx = np.unique(
        np.r_[np.arange(0, len(x), 20), np.argmin(abs(ratio)), np.argmax(abs(ratio))]
    )
    h, u, t, *_ = E.energy(new, x[idx])
    direct = t * s[idx] * np.exp(u - l[idx])
    err = np.stack([direct - ratio[idx], 1e6 / 136 * (h - (H[idx] @ v) / ratio[idx])], 1)
    save(
        "basis",
        P=P,
        H=H,
        q=q.ravel(),
        v=v,
        energy=e,
        errors=errors,
        probe=idx,
        residual=err,
        **meta,
    )
    assert (abs(err) < [1e-7, 1e-4]).all() and (abs(t) == 1).all()
    save("refit", **new)
    return new


def main():
    guard = json.loads(Path("check-parent.json").read_text())
    assert guard["rs"] == 30 and np.all(
        np.abs(guard["errors"]["parent"]) < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]
    )
    t0 = now()
    I, models = load(30)
    p = models["parent"]
    E = Engine(I, p, "double")
    x, meta = draw(E, p, 1363002, 32, t0)
    rows = score(E, p, x)
    save("test", parent=rows, elapsed=now() - t0, **meta)
    t = control(rows)
    print(
        "parent",
        t["energy"],
        t["baseline_z"],
        t["kinetic"]["status"],
        t["diagnostics"]["status"],
        int(now() - t0),
        flush=True,
    )
    if not t["passed"]:
        raise SystemExit("parent control failed")
    train, m = draw(E, p, 1363001, 10, t0)
    new = fit(E, p, train, t0, m)
    elapsed = now() - t0
    trial = score(E, new, x)
    save("test", parent=rows, trial=trial, before_trial=elapsed, elapsed=now() - t0, **meta)
    report()


if __name__ == "__main__":
    main()
