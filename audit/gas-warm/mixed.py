"""Reconstruct launches, then a prospective matched test at a fixed 200 proposals."""

from pathlib import Path
import hashlib
import json
import numpy as np
from engine import Engine
from states30 import load
from fccfit import now, save, score
from frozen import base, digest


def initial(E, rng, n):
    return (rng.random((n, 136, 3)) * E.cell.box * 30).reshape(n, -1)


def trace(E, w, X, rng, widths=None, mix=False):
    x = X.copy()
    tau = 1.0
    logs = [E.run(w, x)[0]]
    stale = []
    accept = []
    taus = []

    def step(x, tau, n, d):
        y, l, a = E.sample(w, x, tau, n, rng.integers(2**62), drift=d)
        assert np.isfinite(y).all() and np.isfinite(l).all()
        return y, l, a

    for j in range(20):
        if widths is not None:
            tau = widths[j]
        before = x
        x, l, a = step(x, tau, 7 if mix else 10, 1)
        if mix:
            x, l, b = step(x, tau / 8, 3, 0)
        else:
            b = 0.0
        stale.append((x == before).all(1))
        accept.append([a, b])
        tau = tau * np.exp(a - 0.6) if widths is None else widths[j + 1]
        taus.append(tau)
        logs.append(l)
    before = x
    x, l, a = step(x, tau, 10, 1)
    logs.append(l)
    stale.append((x == before).all(1))
    before = x
    x, l, b = step(x, tau / 8, 10, 0)
    logs.append(l)
    stale.append((x == before).all(1))
    accept.append([a, b])
    assert np.isfinite(logs).all()
    return x, dict(
        logs=np.array(logs), stale=np.array(stale), accept=np.array(accept), taus=taus
    )


def replay(E, p):
    for seed, f in [
        (1363002, "gas-transfer/fcc/test.npz"),
        (1363003, "gas-refit/fcc/reverse.npz"),
        (1363011, "gas-order/fcc/fresh.npz"),
    ]:
        t = now()
        a = dict(np.load(base.parent / f))
        assert seed == int(a["seed"])
        bank = a["parent"] if "parent" in a else a["rows"][0]
        w = (
            p
            if seed != 1363003
            else dict(np.load(base.parent / "gas-refit/fcc/refit.npz"))
        )
        rng = np.random.default_rng(seed)
        X = initial(E, rng, bank.shape[1])
        y, r = trace(E, w, X, rng)
        np.testing.assert_allclose(r["taus"], a["warm"][:, 0], rtol=0, atol=1e-12)
        np.testing.assert_allclose(r["accept"][-1], a["accept"][0], rtol=0, atol=1e-12)
        np.testing.assert_allclose(r["logs"][-1], bank[0, :, 1], rtol=0, atol=1e-7)
        save("history-" + str(seed), **r, seed=seed, seconds=now() - t)
        print("matched", seed, round(now() - t, 2), flush=True)


def compare(E, p):
    seed = 1363031
    init, control, mixed = [
        np.random.default_rng(a) for a in np.random.SeedSequence(seed).spawn(3)
    ]
    ref = np.load(base / "fcc/fresh.npz")
    assert int(ref["seed"]) == 1363011
    widths = np.r_[1.0, ref["warm"][:, 0]]
    X = initial(E, init, 128)
    out = []
    cost = []
    rows = []
    positions = []
    for mix, rng in [(False, control), (True, mixed)]:
        t = now()
        x, s = trace(E, p, X, rng, widths=widths, mix=mix)
        dt = now() - t
        v = score(E, p, x, chains=128)[0]
        np.testing.assert_allclose(s["logs"][-1], v[:, 1], rtol=0, atol=1e-7)
        cost.append([dt, now() - t - dt])
        rows.append(v)
        out.append(s)
        positions.append(x)
        print("mixed", mix, cost[-1], flush=True)
    pos = np.stack(positions)
    save("mixed-pos", x=pos)
    save(
        "mixed",
        seed=seed,
        binary=digest(E.lib._name),
        rows=rows,
        seconds=cost,
        positions=hashlib.sha256(pos.tobytes()).hexdigest(),
        **{k: np.stack([r[k] for r in out]) for k in out[0]},
    )


if __name__ == "__main__":
    I, m = load(30)
    p = m["parent"]
    E = Engine(I, p, "double")
    info = json.loads(Path("probe.json").read_text())
    assert info["passed"] and digest(E.lib._name) == info["binary"]
    replay(E, p)
    compare(E, p)
