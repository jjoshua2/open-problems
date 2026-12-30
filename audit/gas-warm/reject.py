"""Reconstruct actual proposal terms for the four historical no-motion paths."""

import json
from pathlib import Path
import subprocess
from time import monotonic
import numpy as np
from engine import Engine
from states30 import load
from mixed import initial
from frozen import base, digest
from report_mixed import histories


def displacement(g, tau):
    # net_run supplies gradients in physical units. The default drift cap is rs/2.
    a = g.reshape(-1, 136, 3) * tau.reshape(-1, 1, 1)
    return (a / np.sqrt(1 + np.sum(a * a, axis=2, keepdims=True) / 15**2)).reshape(
        -1, 408
    )


def replay(E, p, h, chain):
    seed = h["seed"]
    trace = np.load(f"history-{seed}.npz")
    rng = np.random.default_rng(seed)
    x = initial(E, rng, h["n"])[chain : chain + 1]
    spec = "".join(f"{rng.integers(2**62)} {chain}\n" for _ in range(22))
    stream = subprocess.check_output(["./draws"], input=spec.encode())
    data = np.frombuffer(stream, dtype=np.float64).reshape(220, 409)
    z = data[:210, :408]
    tau = np.repeat(np.r_[1.0, trace["taus"]], 10)
    old, _, g, _ = E.run(p, x, 1)
    np.testing.assert_allclose(old[0], trace["logs"][:22, chain], rtol=0, atol=1e-7)
    shift = displacement(g, tau)
    y = x + shift + np.sqrt(tau[:, None]) * z
    new, _, back, _ = E.run(p, y, 1)
    u = (x - y - displacement(back, tau)) / np.sqrt(tau[:, None])
    # log target ratio and reverse-minus-forward log proposal density.
    a = 2 * (new - old[0])
    b = 0.5 * np.sum(z * z - u * u, axis=1)
    threshold = np.log(data[:, 408])
    assert np.isfinite([a, b, threshold[:210]]).all()
    assert (a + b < threshold[:210]).all()
    table = np.column_stack([a, b, threshold[:210]])
    # The plain block is sequential because it does move.
    accepted = []
    rows = []
    l = old[0]
    for j in range(210, 220):
        y = x + np.sqrt(tau[-1] / 8) * data[j, :408]
        t = E.run(p, y)[0][0]
        rows.append([2 * (t - l), 0.0, threshold[j]])
        if 2 * (t - l) > threshold[j]:
            x, l = y, t
            accepted.append(j + 1)
    assert accepted
    np.testing.assert_allclose(l, trace["logs"][-1, chain], rtol=0, atol=1e-7)
    i = np.argmax(a + b)
    summary = dict(
        seed=seed,
        chain=chain,
        positive_target=int((a > 0).sum()),
        target_above_log_uniform=int((a > threshold[:210]).sum()),
        median_target=float(np.median(a)),
        median_reverse=float(np.median(b)),
        median_total=float(np.median(a + b)),
        best_total=float((a + b)[i]),
        best_margin=float((a + b - threshold[:210]).max()),
        accepted_plain=accepted,
    )
    return summary, np.vstack([table, rows])


if __name__ == "__main__":
    start = monotonic()
    I, m = load(30)
    E = Engine(I, m["parent"], "double")
    assert digest(E.lib._name) == json.loads(Path("probe.json").read_text())["binary"]
    out = []
    rows = []
    for h in histories():
        p = (
            m["parent"]
            if h["seed"] != 1363003
            else dict(np.load(base.parent / "gas-refit/fcc/refit.npz"))
        )
        for case in h["cases"]:
            assert case["fixed_through_210"]
            d, v = replay(E, p, h, case["chain"])
            out.append(d)
            rows.append(v)
            print(d, flush=True)
    np.savez_compressed(
        "proposal-terms.npz",
        terms=rows,
        columns=["target", "reverse_minus_forward", "log_uniform"],
    )
    Path("rejections.json").write_text(
        json.dumps(
            dict(cases=out, seconds=monotonic() - start), allow_nan=False, indent=2
        )
        + "\n"
    )
