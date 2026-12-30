"""Fixed, new starts. Alternate timings of the two matched arms."""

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
from exchange import step, exchanges
from hamiltonian import calibrate, attempt
from stress import coordinates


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
    seed = 1363062
    init, *streams = [
        np.random.default_rng(a) for a in np.random.SeedSequence(seed).spawn(3)
    ]
    widths = np.r_[1.0, np.load(base / "fcc/fresh.npz")["warm"][:, 0]]
    start = now()
    pilot = coordinates("ratio-120")[:, -1].reshape(48, 408)
    width, trials, errors = calibrate(E, p, pilot)
    cal_seconds = now() - start
    print("calibration", trials, width, errors, cal_seconds, flush=True)
    x, h = trace(E, p, initial(E, init, 16), init, widths=widths, mix=True)
    fork = measure(E, p, q, x, h["logs"][-1])
    tau = widths[-1]
    save(
        "trajectory-launch",
        seed=seed,
        sha=gate["trial"],
        binary=gate["binary"],
        fork=fork,
        widths=widths,
        seconds=now() - start - cal_seconds,
        cal_seconds=cal_seconds,
        calibration=pilot,
        width=width,
        trials=trials,
        errors=errors,
        **h,
    )
    print("launch", now() - start, flush=True)
    chains = [x.copy(), x.copy()]
    for first in range(0, 320, 40):
        bank = [[], []]
        pos = [[], []]
        seconds = [[], []]
        acc = [[], []]
        ham = []
        for j in range(first, first + 40):
            for arm in (j % 2, 1 - j % 2):
                t = now()
                rng = streams[arm]
                if arm == 0:
                    y, l, (a, b), sw = step(E, p, chains[0], tau, rng, 8)
                else:
                    z, stats = attempt(E, p, chains[1], width, rng)
                    ham.append(stats)
                    a = stats[:, 5].mean()
                    y, l, b = E.sample(p, z, tau / 8, 2, rng.integers(2**62), drift=0)
                    y, l, sw = exchanges(E, p, y, l, rng, 8)
                obs = measure(E, p, q, y, l)
                seconds[arm].append(now() - t)
                bank[arm].append(obs)
                pos[arm].append(y.copy())
                acc[arm].append([a, b, sw[:, :, 5].mean()])
                chains[arm] = y
            if (j + 1) % 8 == 0:
                print("cycles", j + 1, now() - start, flush=True)
        key = f"trajectory-{first:03d}"
        X = np.array(pos)
        np.save(key + "-positions.npy", X)
        save(
            key,
            seed=seed,
            first=first,
            fields=bank,
            accept=acc,
            seconds=seconds,
            ham=ham,
            positions=hashlib.sha256(X.tobytes()).hexdigest(),
        )


if __name__ == "__main__":
    run()
