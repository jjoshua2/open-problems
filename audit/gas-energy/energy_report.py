"""Predeclared comparisons. No clipped observations or adjusted decisions."""

import json
import sys
from pathlib import Path

import numpy as np
from qrec_verify import stats
from report import summary, means
from order import time_stats, group
from analysis30 import splits
from frozen import base, terms, digest
from report_warm import arm, rates
from ratio_report import signed
from long_report import summarize
from read_energy import BCC, SCREEN, CONFIRM, layout, bank, liquid, read, event


def difference(p, q):
    se = np.hypot(p[1], q[1])
    value = p[0] - q[0]
    return dict(gain=value, se=se, z=value / se)


def primary(x):
    mu, se = means(x.T)
    return [mu, max(se, stats.sigma_estimates(x.T)["sigma_blocking"])]


def peak(x):
    return np.unravel_index(np.argmax(np.abs(x)), x.shape)


def jack_means(x):
    m = x.mean(0)
    return (m.sum() - m) / (len(m) - 1)


def pair(a, b):
    ea, eb = a[:, :, 0], b[:, :, 0]
    dw = 2 * (b[:, :, 1] - a[:, :, 1])
    w = np.exp(dw - dw.max())
    total, weights = (w * eb).sum(0), w.sum(0)
    full = ea.mean() - total.sum() / weights.sum()
    dropped = jack_means(ea) - (total.sum() - total) / (weights.sum() - weights)
    return full, dropped


def validate_pair(c, a, b, sign=1):
    g, j = pair(a, b)
    np.testing.assert_allclose(
        [sign * g, j.std() * np.sqrt(j.size - 1), abs(j - g).max()],
        [c["raw"], c["se"], c["max_chain_shift"]],
        rtol=0,
        atol=2e-9,
    )
    return [float((sign * j).min()), float((sign * j).max())]


def bcc_arm(seed):
    info, a = bank(seed)
    r = a["rows"]
    x = r[:, :, 0]
    full = summary(np.concatenate([r, a["ql"][1::2, :, :1]], axis=2))
    names = ["parent", "joint"] if seed == BCC[0] else ["joint", "parent"]
    sign = 1 if seed == BCC[0] else -1
    rows = np.stack([r[3::4], a["other"]])
    s = a["signs"]
    cross = splits(
        rows, np.stack([np.ones_like(s), s]), names, dict(gain=[sign, -sign]), True
    )
    gain = cross["all"]["gain"]
    limits = validate_pair(gain, *rows, sign)
    value, impact, _ = terms(*rows, s, -sign, 1)
    np.testing.assert_allclose(value, gain["raw"], rtol=0, atol=2e-9)
    pt = peak(impact)
    ol = time_stats(a["ql"][:, :, 0].T)
    g = group(x.T)
    gates = dict(
        order=ol["rhat"] < 1.01,
        order_start=abs(ol["start_z"]) < 3,
        energy_start=abs(g["start_z"]) < 3,
        kinetic=full["kinetic"]["value"] < 3,
        diagnostics=full["diagnostics"]["status"] != "fail",
        cross=gain["raw"] > 0,
    )
    extreme = dict(
        direct=event(BCC, peak(x - x.mean()), seed),
        cross=event(BCC, (4 * pt[0] + 3, pt[1]), seed),
    )
    return dict(
        **info,
        direct=full,
        order=ol,
        log=time_stats(a["ql"][:, :, 1].T),
        energy_groups=g,
        estimate=primary(x),
        cross=cross,
        cross_deletions=limits,
        gates=gates,
        direct_drop=jack_means(x).tolist(),
        extremes=extreme,
        max_sample_change=abs(x - x.mean()).max() / (x.size - 1),
    ), x


def bcc():
    (p, a), (q, b) = map(bcc_arm, BCC)
    gain = difference(p["estimate"], q["estimate"])
    prior = [-7696.383, 0.063]
    leave = np.r_[
        np.array(p["direct_drop"]) - b.mean(), a.mean() - np.array(q["direct_drop"])
    ]
    by = {}
    for key, axis in [("time", 0), ("start", 1)]:
        by[key] = [
            difference(primary(i), primary(j))
            for i, j in zip(np.split(a, 2, axis=axis), np.split(b, 2, axis=axis))
        ]
    gates = dict(
        independent=gain["z"] > 2,
        parent=all(p["gates"].values()),
        joint=all(q["gates"].values()),
    )
    extremes = {
        k + "_" + z: x
        for k, y in [("parent", p), ("joint", q)]
        for z, x in y["extremes"].items()
    }
    return dict(
        parent=p,
        joint=q,
        comparison=gain,
        by=by,
        deletion_span=[leave.min(), leave.max()],
        parent_vs_457=difference(prior, p["estimate"]),
        joint_vs_457=difference(prior, q["estimate"]),
        joint_vs_listed=difference([-7680.3, 0.2], q["estimate"]),
        gates=gates,
        passed=all(gates.values()),
        extremes=extremes,
    )


def fcc(seeds):
    rows, f, d, info = liquid(seeds)
    _, order = layout(seeds)
    half = len(order) // 2
    cal = read(base.parent / "gas-warm/fcc/fcc-plan.json")
    assert cal["input"] == digest(base / "fcc/fresh.npz")
    main, impact = arm(rows, cal)
    c = main["contrasts"]["all"]
    g = c["gain"]
    j = validate_pair(g, *rows)
    se = max(g["se"], g["influence"]["sigma_blocking"])
    trial = c["states"]["robust"]
    x = rows[0, :, :, 0]
    check = primary(x)
    ratio = signed(f)
    diag = {
        k: summarize(y) for k, y in [("ratio", ratio), ("log", f[:, :, 0]), ("spin", d)]
    }
    gates = {
        k: max(z["rhat"] for z in [v["full"], *v["halves"]]) < 1.01
        for k, v in diag.items()
    }
    gates.update({k + "_start": abs(v["start"]["z"]) < 3 for k, v in diag.items()})
    sub = {}
    for key, ix in [
        ("high", np.arange(half)),
        ("low", np.arange(half, 2 * half)),
        ("seed1", np.flatnonzero(order < half)),
        ("seed2", np.flatnonzero(order >= half)),
    ]:
        r, _ = arm(np.take(rows, ix, axis=2), cal)
        t = r["contrasts"]["all"]
        sub[key] = dict(
            parent=r["parent"],
            gain=t["gain"],
            trial=t["states"]["robust"],
            kinetic=r["kinetic"],
            indices=ix.tolist(),
            status=r["diagnostics"]["status"],
            warnings=[z for z in r["diagnostics"]["gates"] if z["status"] != "pass"],
        )
    for a, b in [("high", "low"), ("seed1", "seed2")]:
        assert sorted(sub[a]["indices"] + sub[b]["indices"]) == list(range(2 * half))
        np.testing.assert_allclose(
            (sub[a]["parent"][0] + sub[b]["parent"][0]) / 2, check[0], atol=1e-9, rtol=0
        )
    starts = [sub[k] for k in ["high", "low"]]
    checks = dict(
        parent=difference(*(s["parent"] for s in starts)),
        gain=difference(*([s["gain"]["raw"], s["gain"]["se"]] for s in starts)),
        trial=difference(*([s["trial"]["energy"], s["trial"]["se"]] for s in starts)),
    )
    gates.update(
        opposed=all(v["opposed"] for v in info),
        launch=bool((f[:, :, 0] >= -200).all()),
        primary=g["raw"] > max(0.03, 3 * se),
        seeds_and_starts=all(t["gain"]["raw"] > 0 for t in sub.values()),
        deletion=j[0] > 0,
        energy_balance=all(abs(z["z"]) < 3 for z in checks.values()),
        parent_kinetic=main["kinetic"]["value"] < 3,
        trial_kinetic=abs(trial["kinetic_gap"]) < 3 * trial["kinetic_se"],
        diagnostics=main["diagnostics"]["status"] != "fail",
    )
    dw = 2 * (rows[1, :, :, 1] - rows[0, :, :, 1])
    w = np.exp(dw - dw.max())
    trial_inf = w / w.mean() * (rows[1, :, :, 0] - trial["energy"])
    trial_sigma = stats.sigma_estimates(trial_inf.T)
    trial_estimate = [trial["energy"], max(trial["se"], trial_sigma["sigma_blocking"])]
    extreme = {
        k: event(seeds, peak(y))
        for k, y in [("parent", x - x.mean()), ("gain", impact), ("trial", trial_inf)]
    }
    return dict(
        arms=info,
        summary=main,
        mixing=diag,
        parts=sub,
        balance=checks,
        chain_order=order.tolist(),
        sign_changes=int((ratio < 0).sum()),
        low=int((f[:, :, 0] < -200).sum()),
        extremes=extreme,
        impact_hits=rates(abs(impact) > cal["influence_p95"]),
        energy_hits=rates(abs(x - cal["energy_center"]) > cal["energy_p95"]),
        gain_se=se,
        threshold=max(0.03, 3 * se),
        deletion_span=j,
        parent_estimate=check,
        trial_sigma=trial_sigma,
        trial_estimate=trial_estimate,
        parent_vs_465=difference([-22654.98, 0.63], check),
        trial_vs_465=difference([-22654.98, 0.63], trial_estimate),
        trial_vs_listed=difference([-22439, 0.7], trial_estimate),
        gates=gates,
        passed=all(gates.values()),
    )


if __name__ == "__main__":
    family = sys.argv[1]
    result = {"bcc": bcc, "screen": lambda: fcc(SCREEN), "fcc": lambda: fcc(CONFIRM)}[
        family
    ]()
    print(family, result["gates"], result["passed"], flush=True)
    Path("report.json").write_text(
        json.dumps(result, allow_nan=False, indent=2, default=lambda x: x.item()) + "\n"
    )
