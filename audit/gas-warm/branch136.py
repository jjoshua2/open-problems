"""Two fixed production windows from the same 24 starts. No adaptive stopping."""

import json
import hashlib
from pathlib import Path
import numpy as np
from engine import Engine
from states30 import load
from prepare136 import validate
from bounded import condition
from fccfit import now, save, score
from frozen import base, calibrate, digest


def run():
    seed = 1363021
    assert json.loads(Path("fcc-plan.json").read_text()) == calibrate("fcc")
    meta = validate()
    I, m = load(30)
    p = m["parent"]
    q = dict(np.load("robust.npz"))
    E = Engine(I, p, "double")
    check = json.loads(Path("probe.json").read_text())
    binary = digest(E.lib._name)
    assert (
        check["passed"]
        and binary
        == check["binary"]
        == json.loads((base / "fcc/probe.json").read_text())["binary"]
    )
    assert meta["arms"]["robust"]["sha"] == digest(base / "fcc/robust.npz")
    t = now()
    init, short, extra, long = [
        np.random.default_rng(x) for x in np.random.SeedSequence(seed).spawn(4)
    ]
    x = (init.random((24, 136, 3)) * E.cell.box * 30).reshape(24, -1)
    tau = 1.0

    def step(x, d, rng):
        y, l, a = E.sample(
            p, x, tau if d else tau / 8, 10, rng.integers(2**62), drift=d
        )
        assert np.isfinite(l).all() and np.isfinite(y).all()
        return y, l, a, (x == y).all(1)

    logs = []
    still = []
    adapt = []
    for _ in range(20):
        x, l, a, s = step(x, 1, init)
        tau *= np.exp(a - 0.6)
        logs.append(l)
        still.append(s)
        adapt.append((tau, a))
    burn = now() - t
    print("fork", tau, burn, flush=True)
    branch = x.copy()
    for _ in range(40):
        branch, l, a, s = step(branch, 1, extra)
        logs.append(l)
        still.append(s)
        adapt.append((tau, a))
    extended = now() - t - burn
    print("extension", extended, flush=True)
    pos = []
    acc = []
    prodlog = []
    repeat = []
    for start, rng in [(x, short), (branch, long)]:
        y = start
        for j in range(32):
            y, _, a, s = step(y, 1, rng)
            y, l, b, u = step(y, 0, rng)
            acc.append([a, b])
            prodlog.append(l)
            repeat.append(s & u)
            pos.append(y.copy())
            if j % 8 == 7:
                print("draw", len(pos), now() - t, flush=True)
    sampling = now() - t
    X = np.stack(pos).reshape(2, 32, 24, 408)
    key = hashlib.sha256(X.tobytes()).hexdigest()
    save("positions", x=X, fork=x, extended=branch)
    rows = []
    risk = []
    timer = []
    for k, w in [("parent", p), ("robust", q)]:
        start = now()
        values = []
        cond = []
        for j, z in enumerate(X.reshape(8, 192, 408)):
            r = score(E, w, z, chains=24)
            l, s, _, O = E.run(w, z, 2)
            np.testing.assert_allclose(l, r[:, :, 1].ravel(), atol=1e-7, rtol=0)
            np.testing.assert_array_equal(s, r[:, :, 2].ravel())
            c = condition(w["cq"], O[:, E.where["cq"]])
            assert np.isfinite(c).all()
            values.append(r)
            cond.append(c)
            print(k, j + 1, now() - start, flush=True)
        rows.append(np.stack(values).reshape(2, 32, 24, 5))
        risk.append(np.stack(cond).reshape(2, 32, 24))
        timer.append(now() - start)
    np.testing.assert_allclose(
        rows[0][:, :, :, 1].reshape(-1, 24), prodlog, atol=1e-7, rtol=0
    )
    save(
        "paired",
        seed=seed,
        sha=digest("robust.npz"),
        binary=binary,
        positions=key,
        rows=rows,
        condition=risk,
        warm=logs,
        still=still,
        adapt=adapt,
        accept=np.array(acc).reshape(2, 32, 2),
        repeat=np.array(repeat).reshape(2, 32, 24),
        burn=burn,
        extension=extended,
        sampling=sampling,
        score_seconds=timer,
    )
    print("complete", now() - t, flush=True)


if __name__ == "__main__":
    run()
