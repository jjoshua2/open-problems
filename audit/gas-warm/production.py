"""One independent mixed launch and 64 fixed production cycles."""

import hashlib
import json
from pathlib import Path
import numpy as np
from engine import Engine
from fccfit import now, save, score
from mixed import initial, trace
from frozen import base, digest
from prepare136 import validate
from states30 import load


def run():
    seed = 1363051
    rng = np.random.default_rng(seed)
    meta = validate()
    I, m = load(30)
    p = m["parent"]
    q = dict(np.load("robust.npz"))
    E = Engine(I, p, "double")
    binary = digest(E.lib._name)
    probe = json.loads(Path("probe.json").read_text())
    assert (
        probe["passed"]
        and probe["binary"]
        == binary
        == json.loads((base / "fcc/probe.json").read_text())["binary"]
    )
    assert (
        digest("robust.npz")
        == meta["arms"]["robust"]["sha"]
        == digest(base / "fcc/robust.npz")
    )
    widths = np.r_[1.0, np.load(base / "fcc/fresh.npz")["warm"][:, 0]]
    tau = widths[-1]
    t = now()
    x, start = trace(E, p, initial(E, rng, 32), rng, widths=widths, mix=True)
    pos = [x]
    logs = [start["logs"][-1]]
    acc = [start["accept"][-1]]
    launch = now() - t
    print("first", launch, flush=True)
    for j in range(1, 64):
        x, _, a = E.sample(p, x, tau, 10, rng.integers(2**62), drift=1)
        x, l, b = E.sample(p, x, tau / 8, 10, rng.integers(2**62), drift=0)
        assert np.isfinite(l).all() and np.isfinite(x).all()
        pos.append(x)
        logs.append(l)
        acc.append([a, b])
        if (j + 1) % 8 == 0:
            print("cycle", j + 1, now() - t, flush=True)
    X = np.stack(pos)
    save("production-pos", x=X[1::2])
    times = [now() - t]
    fields = []
    rows = []
    for name, w in [("parent", p), ("robust", q)]:
        begin = now()
        l, s, *_ = E.run(w, X.reshape(-1, 408))
        ls = np.stack([l, s], axis=-1).reshape(64, 32, 2)
        if name == "parent":
            np.testing.assert_allclose(ls[:, :, 0], logs, atol=1e-7, rtol=0)
        fields.append(ls)
        values = []
        for j, z in enumerate(X[1::2].reshape(8, 128, 408)):
            values.append(score(E, w, z, chains=32))
            print(name, j + 1, now() - begin, flush=True)
        v = np.concatenate(values)
        np.testing.assert_allclose(v[:, :, 1:3], ls[1::2], atol=1e-7, rtol=0)
        rows.append(v)
        times.append(now() - begin)
    save(
        "production",
        seed=seed,
        binary=binary,
        sha=digest("robust.npz"),
        rows=rows,
        fields=fields,
        warm=start["logs"],
        widths=widths,
        accept=acc,
        warm_accept=start["accept"][:20],
        positions=hashlib.sha256(X[1::2].tobytes()).hexdigest(),
        seconds=times,
        launch=launch,
    )


if __name__ == "__main__":
    run()
