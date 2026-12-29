"""Analyze the complete fresh run without fitting. Positive gain favors the fourth round."""

import json
from pathlib import Path

import numpy as np
from report import estimate, paired, parent
from reverse import BLOCK
from sensitivity import check, influence


def compare(e, l, t, g, sign):
    # Sampling distribution is the candidate. State 1 is #431.
    r = paired(e, l, t - g, sign)
    raw, adj = influence(e, l, sign)
    return {
        "estimate": r["delta"][1],
        "jackknife_se": r["se"][1],
        "max_delete_shift": r["max_delete_shift"][1],
        "flips": int((sign[1] < 0).sum()),
        "raw": check(raw[1]),
        "adjusted": check(adj[1]),
        "max_log_difference": float(abs(l[1] - l[0]).max()),
    }


def stratified(e, l):
    # Post-hoc sensitivity. Preserve the allocation of 32 chains to each start.
    assert e.shape == l.shape == (2, 64, 256)
    logw = 2 * (l[1] - l[0])
    w = np.exp(logw - logw.max())
    # Common offset avoids cancellation between two extensive energies.
    a = (e[0] - e[0].mean()).mean(1)
    b = (w * (e[1] - e[0].mean())).mean(1)
    c = w.mean(1)
    rng = np.random.default_rng(8064299)
    samples = []
    for _ in range(100):
        ix = rng.integers(32, size=(1000, 64))
        ix[:, 32:] += 32
        samples.append(b[ix].sum(1) / c[ix].sum(1) - a[ix].mean(1))
    gains = np.concatenate(samples)
    return {
        "seed": 8064299,
        "n": int(len(gains)),
        "point": float(b.sum() / c.sum() - a.mean()),
        "sigma": float(gains.std(ddof=1)),
        "percentile_95": np.quantile(gains, [0.025, 0.975]).tolist(),
    }


def run():
    chunks = []
    for i in range(0, 256, BLOCK):
        with np.load(f"reverse-{i:03}.npz", allow_pickle=False) as a:
            assert int(a["first"]) == i and int(a["seed"]) == 8064202
            assert (
                str(a["weights"])
                == "f4d7134bcd7d4e448fd8356d7ba6a77ec58dce7d50e103230312ab6bc58ad56d"
            )
            chunks.append(dict(a))
    assert len({str(a["positions_sha256"]) for a in chunks}) == len(chunks)
    for a in chunks:
        for k in ("warm", "tau"):
            np.testing.assert_array_equal(a[k], chunks[0][k])
    data = dict(chunks[-1])
    for field in ("rows", "accept", "original", "phase"):
        data[field] = np.concatenate([a[field] for a in chunks])
    assert data["rows"].shape == (256, 64, 5)
    assert data["original"].shape == (256, 64, 4)
    e, l, t, g = np.stack([data["rows"][:, :, :4], data["original"]]).transpose(3, 0, 2, 1)
    sign = np.stack([np.ones_like(e[0]), data["phase"].T])
    assert (abs(sign) == 1).all() and np.isfinite([e, l, t, g]).all()
    out = {
        "sampled": "fourth",
        "reweighted": "frozen #431",
        "gain": "original minus fourth, microHa/e",
        "columns": [
            "raw",
            "adjusted",
            "cross",
            "original_kinetic_gap",
            "weight_fraction",
            "overlap",
        ],
        "replay_seconds": sum(float(a["replay_seconds"]) for a in chunks),
        "direct": parent(data),
    }
    for name, a, b in [
        ("all", slice(None), slice(None)),
        ("ordered", slice(32), slice(None)),
        ("uniform", slice(32, None), slice(None)),
        ("early", slice(None), slice(128)),
        ("late", slice(None), slice(128, None)),
    ]:
        out[name] = compare(*(x[:, a, b] for x in (e, l, t, g, sign)))
        print(name, out[name]["estimate"][:2], out[name]["jackknife_se"][:2])
    # Post-hoc sensitivity at the largest direct energy in the first
    # interval, and at the most influential row of the complete series.
    # Neither deletion enters the reported estimate or any gate.
    pos = np.unravel_index(e[0, :, :BLOCK].T.argmax(), (BLOCK, 64))
    u, _ = influence(e, l, sign)
    worst = np.unravel_index(abs(u[1].T).argmax(), u[1].T.shape)
    args = (e, l, t - g, sign)
    full = estimate(*args)[1, :2]
    out["stratified_bootstrap"] = stratified(e, l)
    np.testing.assert_allclose(out["stratified_bootstrap"]["point"], full[0], rtol=0, atol=1e-9)
    out["sensitivity_only"] = {}
    for which, (step, chain) in [("peak_first_interval", pos), ("largest_influence", worst)]:
        j = chain * e.shape[2] + step
        without_row = estimate(*(np.delete(a.reshape(2, 1, -1), j, axis=2) for a in args))[
            1, :2
        ]
        without_chain = estimate(*(np.delete(a, chain, axis=1) for a in args))[1, :2]
        out["sensitivity_only"][which] = dict(
            step=int(step),
            chain=int(chain),
            energy=e[:, chain, step].tolist(),
            row_shift=(without_row - full).tolist(),
            chain_shift=(without_chain - full).tolist(),
        )
    print(out["direct"]["start_z"], out["direct"]["combined"]["diagnostics"]["status"])
    Path("confirmation.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
