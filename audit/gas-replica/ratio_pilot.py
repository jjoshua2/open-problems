"""Measure signed ratios only. No energy is selected from the pilot."""

from pathlib import Path
import hashlib
import json
import numpy as np
from engine import Engine
from states30 import load
from prepare136 import validate
from mixed import initial, trace
from frozen import digest, base
from fccfit import save, now
from exchange import step


def measure(E, p, q, x, l):
    v, s, *_ = E.run(p, x)
    t, r, *_ = E.run(q, x)
    np.testing.assert_allclose(l, v, rtol=0, atol=1e-7)
    assert np.isfinite([v, t]).all() and (abs(s) == 1).all() and (abs(r) == 1).all()
    return np.stack([v, s, t, r], axis=-1)


def run():
    seed = 1363061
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
    assert E.n == 136 and E.nup == 85
    init, *streams = [
        np.random.default_rng(x) for x in np.random.SeedSequence(seed).spawn(3)
    ]
    widths = np.r_[1.0, np.load(base / "fcc/fresh.npz")["warm"][:, 0]]
    start = now()
    x, h = trace(E, p, initial(E, init, 24), init, widths=widths, mix=True)
    fork = measure(E, p, q, x, h["logs"][-1])
    tau = widths[-1]
    launch = now() - start
    print("launch", launch, flush=True)
    save(
        "launch",
        seed=seed,
        binary=gate["binary"],
        sha=gate["trial"],
        widths=widths,
        fork=fork,
        seconds=launch,
        **h,
    )
    chains = [x.copy(), x.copy()]
    record = {}
    for first in range(0, 160, 40):
        bank = [[], []]
        pos = [[], []]
        accept = [[], []]
        seconds = [[], []]
        swaps = []
        for j in range(first, first + 40):
            # Alternate execution order. Each arm has its own RNG and 20 proposals.
            for arm in [j % 2, 1 - j % 2]:
                t = now()
                y, l, a, audit = step(
                    E, p, chains[arm], tau, streams[arm], 8 * arm, record
                )
                if arm:
                    swaps.append(audit)
                obs = measure(E, p, q, y, l)
                seconds[arm].append(now() - t)
                bank[arm].append(obs)
                pos[arm].append(y.copy())
                accept[arm].append(a)
                chains[arm] = y
            if (j + 1) % 8 == 0:
                print("cycles", j + 1, now() - start, flush=True)
        key = f"ratio-{first:03d}"
        X = np.array(pos)
        np.save(key + "-positions.npy", X)
        save(
            key,
            seed=seed,
            first=first,
            fields=bank,
            accept=accept,
            seconds=seconds,
            swaps=swaps,
            positions=hashlib.sha256(X.tobytes()).hexdigest(),
        )
        save(
            "exchange-examples",
            before=[r[0] for r in record.values()],
            after=[r[1] for r in record.values()],
            draw=[r[2] for r in record.values()],
        )


if __name__ == "__main__":
    run()
