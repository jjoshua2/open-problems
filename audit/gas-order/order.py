"""Compare structural time scales with paired energy sensitivity without pooling experiments."""

import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from analysis30 import splits
from qrec_verify import stats
from report import summary, means
from sensitivity import influence

prev = Path(__file__).resolve().parents[1] / "gas-refit/bcc"
lock = "27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2"


def saved(name):
    reverse = name == "direct"
    p = "back" if reverse else "joint"
    b = [dict(np.load(f)) for f in sorted(prev.glob(p + "-*.npz"))]
    assert len(b) == (5 if reverse else 8)
    meta = np.load(prev / ("direct-sampler.npz" if reverse else "sampler.npz"))
    for i, a in enumerate(b):
        assert str(a["positions"]) == meta["hashes"][i]
        assert str(a["sha"] if reverse else a["sha"][0]) == lock
    v = np.concatenate([a["trial" if reverse else "base"] for a in b])
    w = np.concatenate([a["rows"] if reverse else a["rows"][0] for a in b])
    s = np.concatenate([a["signs"] if reverse else a["signs"][0] for a in b])
    return np.stack([v[:, :, :4], w]), s, v[:, :, 4].T, v[:, :, 1].T, reverse


def current(name="pilot"):
    seed, blocks, n = {"pilot": (1006411, 1024, 24), "long": (1006421, 2048, 32)}[name]
    d = dict(np.load("pilot.npz"))
    assert int(d["seed"]) == seed and str(d["sha"]) == lock
    assert d["ql"].shape == (blocks, n, 2) and d["rows"].shape == (blocks // 4, 2, n, 4)
    assert d["warm"].shape == (79, n)
    np.testing.assert_allclose(
        d["ql"][3::4, :, 1], d["rows"][:, 0, :, 1], rtol=0, atol=1e-7
    )
    return (
        d["rows"].transpose(1, 0, 2, 3),
        d["signs"],
        *d["ql"].transpose(2, 1, 0),
        True,
    )


def group(x):
    u, v = np.split(x, 2)
    a, b = means(u), means(v)
    return dict(
        all=means(x), ordered=a, uniform=b, start_z=(a[0] - b[0]) / np.hypot(a[1], b[1])
    )


def time_stats(x):
    parts = np.split(x, 4, axis=1)
    q0 = parts[0].mean(1)
    q1 = parts[-1].mean(1)
    delta = group((q1 - q0)[:, None])
    return dict(
        **group(x),
        **stats.ess(x),
        rhat=stats.rhat(x)["rhat"],
        quarters=[group(a) for a in parts],
        late_minus_early=delta,
        halves_correlation=float(
            np.corrcoef(
                x[:, : x.shape[1] // 2].mean(1), x[:, x.shape[1] // 2 :].mean(1)
            )[0, 1]
        ),
        acf={
            str(lag): float(np.corrcoef(x[:, :-lag].ravel(), x[:, lag:].ravel())[0, 1])
            for lag in (1, 4, 8, 16, 32, 64)
            if 2 * lag < x.shape[1]
        },
    )


def association(q, y, rebuild=None):
    def cor(a, b):
        return float(np.corrcoef(a.ravel(), b.ravel())[0, 1])

    def center(a):
        return a - a.mean(1, keepdims=True)

    # Slope times a one-standard-deviation movement in order. Error by chain.
    def effect(q, y):
        return np.mean((q - q.mean()) * (y - y.mean())) / q.std()

    j = np.array(
        [
            effect(
                np.delete(q, i, 0),
                np.delete(y, i, 0) if rebuild is None else rebuild(i),
            )
            for i in range(len(q))
        ]
    )
    return dict(
        between=cor(q.mean(1), y.mean(1)),
        within=cor(center(q), center(y)),
        effect=effect(q, y),
        se=j.std() * np.sqrt(len(q) - 1),
    )


def slope():
    # Frozen on the first, parent-density bank. Never adjust an energy.
    _, _, x, y, _ = saved("bcc")
    return float(np.mean((x - x.mean()) * (y - y.mean())) / np.var(x))


def structure(q, l):
    beta = slope()
    resid = l - beta * (q - q.mean())

    def change(x):
        means = x.mean(1)
        return np.std(means, ddof=1)

    return dict(
        slope=beta,
        residual_log_rhat=stats.rhat(resid)["rhat"],
        residual_log_iat=stats.ess(resid)["iat"],
        fraction_log_between_removed=1 - (change(resid) / change(l)) ** 2,
        fraction_log_total_removed=1 - np.var(resid) / np.var(l),
        predicted_order_rhat_approx=np.sqrt(
            1 + (stats.ess(q)["iat"] - 1) / (q.shape[1] // 2)
        ),
    )


def temporal_contrast(r, reverse, chunks):
    # Preserve each chain's paired early and late estimates in every deletion.
    def ratios(a):
        w = np.exp(2 * (a[1, :, :, 1] - a[0, :, :, 1]))
        u = a[0, :, :, 0].mean(0)
        z = (w * a[1, :, :, 0]).mean(0)
        mass = w.mean(0)
        t = np.stack([u, z, mass])
        total = t.sum(1)

        def diff(v, n):
            return (v[0] / n - v[1] / v[2]) * (-1 if reverse else 1)

        return diff(total, len(u)), diff(total[:, None] - t, len(u) - 1)

    pieces = np.split(r, chunks, axis=1)
    start, j0 = ratios(pieces[0])
    end, j1 = ratios(pieces[-1])
    d = j1 - j0
    return [end - start, d.std() * np.sqrt(len(d) - 1)]


def full(name):
    r, s, q, l, rev = current(name) if name in ("pilot", "long") else saved(name)
    stride = q.shape[1] // r.shape[1]
    Q = q[:, stride - 1 :: stride]
    sg = np.stack([np.ones_like(s), s])
    key = ["candidate", "parent"] if rev else ["parent", "candidate"]
    contrast = dict(gain=[-1, 1] if rev else [1, -1])

    # Influence in energy units is the centered first-order contribution to the gain.
    def contribution(omit=None):
        a, b = r, sg
        if omit is not None:
            a, b = np.delete(r, omit, axis=2), np.delete(sg, omit, axis=2)
        return influence(*a.transpose(3, 0, 2, 1)[:2], b.transpose(0, 2, 1))[0][1] * (
            1 if rev else -1
        )

    impact = contribution()
    report = splits(r, sg, key, contrast, True)
    out = dict(
        order=time_stats(q),
        log=time_stats(l),
        energy=time_stats(r[0, :, :, 0].T),
        paired_influence=time_stats(impact),
        log_vs_order=association(q, l),
        energy_vs_order=association(Q, r[0, :, :, 0].T),
        gain_vs_order=association(Q, impact, contribution),
        structure=structure(q, l),
        energy_stride=stride,
        paired=report,
    )
    out["descriptive_start_gap_from_order"] = float(
        out["gain_vs_order"]["effect"]
        * (Q[: len(Q) // 2].mean() - Q[len(Q) // 2 :].mean())
        / Q.std()
    )
    # A first-order contrast in time windows is insufficient. Recompute the ratios.
    out["windows"] = []
    for ix in np.split(np.arange(r.shape[1]), 4):
        u = splits(r[:, ix], sg[:, ix], key, contrast, True)
        out["windows"].append({k: u[k]["gain"] for k in ["all", "ordered", "uniform"]})
    out["last_minus_first_quarter"] = temporal_contrast(r, rev, 4)
    out["second_minus_first_half"] = temporal_contrast(r, rev, 2)
    if name not in ("pilot", "long"):
        before = json.loads((prev / (name + ".json")).read_text())["all"][
            "gain" if rev else "joint"
        ]
        for k in ["se", "raw", "adjusted"]:
            np.testing.assert_allclose(
                report["all"]["gain"][k], before[k], atol=1e-10, rtol=0
            )
    else:
        d = dict(np.load("pilot.npz"))
        series = np.concatenate([r[0], Q.T[:, :, None]], axis=2)
        out["diagnostics"] = {
            k: summary(x)
            for k, x in zip(
                ("combined", "ordered", "uniform"),
                (series, *np.split(series, 2, axis=1)),
            )
        }
        out["warm"] = [group(a[:, None]) for a in d["warm"]]
        out["acceptance"] = d["accept"].mean(0).tolist()
        out["time"] = [float(d[k]) for k in ("burn", "seconds")]
        out["order_by_64"] = [group(x) for x in np.split(q, q.shape[1] // 64, axis=1)]
        out["rhat_prefix"] = {
            str(n): stats.rhat(q[:, :n])["rhat"]
            for n in (128, 256, 320, 512, 768, 1024, 1536, 2048)
            if n <= q.shape[1]
        }
        par = report["all"]["states"]["parent"]
        out["parent_z"] = abs(par["energy"] + 7696.383) / np.hypot(0.063, par["se"])
        out["start_gain_z"] = (
            report["ordered"]["gain"]["raw"] - report["uniform"]["gain"]["raw"]
        ) / np.hypot(report["ordered"]["gain"]["se"], report["uniform"]["gain"]["se"])
    return out


if __name__ == "__main__":
    assert hashlib.sha256((prev / "joint.npz").read_bytes()).hexdigest() == lock
    for name in sys.argv[1:]:
        assert name in ("bcc", "direct", "pilot", "long")
        z = full(name)
        for k in ("order", "log", "energy", "paired_influence"):
            h = z[k]
            print(
                name,
                k,
                "rhat, IAT, start, half corr",
                *[
                    round(h[x], 4)
                    for x in ("rhat", "iat", "start_z", "halves_correlation")
                ],
            )
        for k in ("log_vs_order", "energy_vs_order", "gain_vs_order"):
            print(name, k, np.round(list(z[k].values()), 5))
        Path(name + "-order.json").write_text(
            json.dumps(z, indent=2, allow_nan=False) + "\n"
        )
