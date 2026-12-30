"""Whole-start paired analysis of the fixed FCC experiment."""

import json
from pathlib import Path
import numpy as np
from qrec_verify import stats
from frozen import base, digest
from exchange import accept, swap


def data():
    launch = dict(np.load("launch.npz"))
    gate = json.loads(Path("native.json").read_text())
    probe = json.loads(Path("probe.json").read_text())
    assert gate["passed"] and probe["passed"]
    assert (
        int(launch["seed"]) == 1363061
        and str(launch["binary"]) == gate["binary"] == probe["binary"]
    )
    assert str(launch["sha"]) == gate["trial"] == digest(base / "fcc/robust.npz")
    np.testing.assert_array_equal(
        launch["widths"][1:], np.load(base / "fcc/fresh.npz")["warm"][:, 0]
    )
    np.testing.assert_allclose(
        launch["fork"][:, 0], launch["logs"][-1], rtol=0, atol=1e-7
    )
    blocks = []
    for first in range(0, 160, 40):
        a = dict(np.load(f"ratio-{first:03d}.npz"))
        assert int(a["seed"]) == 1363061 and int(a["first"]) == first
        assert a["fields"].shape == (2, 40, 24, 4) and a["swaps"].shape == (
            40,
            8,
            24,
            6,
        )
        assert a["seconds"].shape == (2, 40) and (a["seconds"] > 0).all()
        blocks.append(a)
    assert len(set(str(b["positions"]) for b in blocks)) == 4
    f, ac, tm = [
        np.concatenate([b[k] for b in blocks], axis=1)
        for k in ["fields", "accept", "seconds"]
    ]
    assert np.isfinite(f).all() and (abs(f[:, :, :, [1, 3]]) == 1).all()
    swaps = np.concatenate([b["swaps"] for b in blocks])
    i, j, l, v, u, k = swaps.transpose(3, 0, 1, 2)
    assert (i == i.astype(int)).all() and (j == j.astype(int)).all()
    assert ((i >= 0) & (i < 85) & (j >= 85) & (j < 136)).all() and (u <= 0).all()
    np.testing.assert_array_equal(accept(l, v, u), k)
    chosen = np.where(k, v, l)
    np.testing.assert_array_equal(l[:, 1:], chosen[:, :-1])
    np.testing.assert_allclose(f[1, :, :, 0], chosen[:, -1], rtol=0, atol=1e-7)
    examples = np.load("exchange-examples.npz")
    x, y = examples["before"], examples["after"]
    a, b, h, z, logu, out = examples["draw"].T
    np.testing.assert_array_equal(swap(x, a.astype(int), b.astype(int)), y)
    np.testing.assert_array_equal(swap(y, a.astype(int), b.astype(int)), x)
    np.testing.assert_array_equal(accept(h, z, logu), out)
    return launch, f, ac, tm, swaps


def signed(f):
    scale = json.loads((base.parent / "gas-warm/fcc/fcc-plan.json").read_text())[
        "scale"
    ]
    return f[..., 1] * f[..., 3] * np.exp(f[..., 2] - f[..., 0]) / scale


def balance(a, b):
    # cycles by matched starts. Positive differences favor larger test values.
    d = (b - a).mean(0)
    se = d.std(ddof=1) / np.sqrt(len(d))
    return dict(means=[a.mean(), b.mean()], difference=d.mean(), se=se, z=d.mean() / se)


def summary(x):
    a = x.T
    return dict(
        **stats.rhat(a),
        **stats.ess(a),
        minimum=float(x.min()),
        maximum=float(x.max()),
        per_start_mean=x.mean(0).tolist(),
        per_start_min=x.min(0).tolist(),
        per_start_max=x.max(0).tolist(),
    )


def compare(x, y, t):
    a, b = summary(x), summary(y)
    return dict(
        bulk_per_cycle=b["ess_bulk"] / a["ess_bulk"],
        bulk_per_second=(b["ess_bulk"] / t[1]) / (a["ess_bulk"] / t[0]),
        tail_per_second=(b["ess_tail"] / t[1]) / (a["ess_tail"] / t[0]),
        rhat_drop=a["rhat"] - b["rhat"],
    )


def run():
    h, f, ac, tm, swaps = data()
    r = signed(f)
    low = (h["logs"][[20, 22]] < -200).sum(1)
    times = tm.sum(1)
    speed = compare(*r, times)
    ratios, logs = balance(*r), balance(*f[:, :, :, 0])
    out = dict(
        launch_seconds=float(h["seconds"]),
        launch_low=low.tolist(),
        still=int(h["stale"][:20].all(0).sum()),
        seconds=times.tolist(),
        speed=speed,
        with_half_launch=compare(*r, times + float(h["seconds"]) / 2),
        ratio=ratios,
        log=logs,
        acceptance=ac.mean(1).tolist(),
        swap_rate=swaps[:, :, :, 5].mean(),
        swap_rates=swaps[:, :, :, 5].mean((0, 1)).tolist(),
        decisions=int(swaps[:, :, :, 5].size),
        accepted=int(swaps[:, :, :, 5].sum()),
        leave_one_out=[compare(*(np.delete(r, i, axis=2)), times) for i in range(24)],
    )
    for ix, name in enumerate(["control", "exchange"]):
        x = r[ix]
        l = f[ix, :, :, 0]
        out[name] = dict(
            ratio=summary(x),
            log=summary(l),
            low=int((l < -200).sum()),
            relative_flips=int((x < 0).sum()),
            abs_change=summary(abs(x - 1)),
            rhat_prefix={
                str(n): stats.rhat(x[:n].T)["rhat"] for n in (32, 64, 96, 128, 160)
            },
            halves=[summary(a) for a in np.split(x, 2)],
            log_halves=[summary(a) for a in np.split(l, 2)],
        )
    out["gates"] = dict(
        speed=bool(speed["bulk_per_second"] >= 1.5),
        ratio_improves=bool(speed["rhat_drop"] > 0),
        launch=bool(low.sum() == 0),
        log_balance=bool(abs(logs["z"]) < 3),
        ratio_balance=bool(abs(ratios["z"]) < 3),
    )
    out["useful_before_probes"] = all(out["gates"].values())
    out["ratio_threshold"] = bool(out["exchange"]["ratio"]["rhat"] < 1.01)
    return out


if __name__ == "__main__":
    v = run()
    print(v["gates"], v["speed"], v["ratio"], v["log"])
    Path("ratio.json").write_text(json.dumps(v, indent=2, allow_nan=False) + "\n")
