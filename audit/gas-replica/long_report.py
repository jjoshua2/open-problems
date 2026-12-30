"""One predeclared assessment after a fixed post-permutation burn."""

import json
import sys
from pathlib import Path
import numpy as np
from qrec_verify import stats
from ratio_report import signed, summary, balance
from spin_count import count
from stress import coordinates
from frozen import digest, base

keys = ["long-warm"] + [f"long-{j:04d}" for j in range(0, 2048, 128)]


def data():
    a = dict(np.load("long-launch.npz"))
    gate = json.loads(Path("native.json").read_text())
    assert (
        int(a["seed"]) == 1363063
        and str(a["sha"]) == digest(base / "fcc/robust.npz") == gate["trial"]
    )
    assert gate["passed"] and str(a["binary"]) == gate["binary"]
    np.testing.assert_array_equal(a["widths"], np.load("launch.npz")["widths"])
    np.testing.assert_array_equal(
        np.sort(a["labels"], axis=1), np.tile(np.arange(136), (8, 1))
    )
    z = (
        a["initial"]
        .reshape(8, 136, 3)[np.arange(8)[:, None], a["labels"]]
        .reshape(8, -1)
    )
    np.testing.assert_array_equal(z, a["changed"])
    g = np.load("spin.npz")
    for k, tag in [("initial", "before"), ("changed", "after")]:
        np.testing.assert_array_equal(count(a[k], g["box"], g["points"], 85), a[tag])
    b = [dict(np.load(k + ".npz")) for k in keys]
    hashes = [str(t["positions"]) for t in b]
    assert len(set(hashes)) == 17
    for i, t in enumerate(b):
        assert int(t["first"]) == (i - 1) * 128 and int(t["seed"]) == 1363063
        assert t["fields"].shape == (128, 8, 4) and (t["seconds"] > 0).all()
    f, tm, ac = [
        np.concatenate([t[k] for t in b]) for k in ("fields", "seconds", "accept")
    ]
    assert np.isfinite(f).all() and (abs(f[:, :, [1, 3]]) == 1).all()
    return a, f, tm, ac, hashes


def select():
    _, f, _, _, hashes = data()
    X = np.concatenate([coordinates(k) for k in keys])
    g = np.load("spin.npz")
    d = count(X, g["box"], g["points"], 85)
    r = signed(f[128:])
    # Strongest signed excursion in each distinct start group.
    ix = np.array([abs(x - 1).argmax() for x in np.split(r, 2, axis=1)])
    ids = ix // 4 * 8 + ix % 4 + np.array([0, 4])
    np.savez_compressed(
        "long-extreme.npz",
        x=X[128:].reshape(-1, 408)[ids],
        d=d,
        index=ids,
        hashes=hashes,
    )


def independent(x):
    u, v = np.split(x.mean(0), 2)
    se = np.sqrt(u.var(ddof=1) / len(u) + v.var(ddof=1) / len(v))
    diff = u.mean() - v.mean()
    return dict(high=u.mean(), low=v.mean(), diff=diff, se=se, z=diff / se)


def summarize(x):
    cuts = [summary(z) for z in np.split(x, 2)]
    full = summary(x)
    return dict(
        full=full,
        halves=cuts,
        mean=x.mean(),
        se=x.mean(0).std(ddof=1) / np.sqrt(x.shape[1]),
        start=independent(x),
        time=balance(*np.split(x, 2)),
        prefix={
            str(n): stats.rhat(x[:n].T)["rhat"]
            for n in [128, 256, 512, 1024, 1536, 2048]
        },
        deletion=[
            stats.rhat(np.delete(x, i, axis=1).T)["rhat"] for i in range(x.shape[1])
        ],
    )


def run():
    a, f, t, ac, hashes = data()
    z = np.load("long-extreme.npz")
    np.testing.assert_array_equal(z["hashes"], hashes)
    d = z["d"]
    assert d.shape == (2176, 8)
    x = signed(f)
    warm = {
        key: np.stack([u[:128, :4].mean(1), u[:128, 4:].mean(1)], 1).tolist()
        for key, u in [("d", d), ("log", f[:, :, 0]), ("ratio", x)]
    }
    out = dict(
        before=a["before"].tolist(),
        after=a["after"].tolist(),
        warm=warm,
        launch=float(a["seconds"]),
        burn=t[:128].sum(),
        seconds=t[128:].sum(),
        acceptance=ac[128:].mean(0).tolist(),
        flips=int((x[128:] < 0).sum()),
        low=int((f[128:, :, 0] < -200).sum()),
    )
    values = {"ratio": x[128:], "log": f[128:, :, 0], "spin": d[128:]}
    out.update({k: summarize(v) for k, v in values.items()})
    gates = dict(
        launch=out["low"] == 0,
        opposed=bool(a["after"][:4].min() > a["after"][4:].max()),
    )
    for key in values:
        v = out[key]
        gates[key] = bool(max(s["rhat"] for s in [v["full"], *v["halves"]]) < 1.01)
        gates[key + "_balance"] = bool(abs(v["start"]["z"]) < 3)
    out.update(gates=gates, passed_before_probes=all(gates.values()))
    return out


if __name__ == "__main__":
    if "--select" in sys.argv:
        select()
    a = run()
    print(a["gates"], a["seconds"])
    for k in ["ratio", "log", "spin"]:
        v = a[k]
        print(k, v["full"]["rhat"], [x["rhat"] for x in v["halves"]], v["start"])
    Path("long.json").write_text(json.dumps(a, allow_nan=False, indent=2) + "\n")
