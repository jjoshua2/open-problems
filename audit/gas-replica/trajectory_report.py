"""Held-out comparison of trajectories with the spin swap schedule fixed."""

from pathlib import Path
import json
import sys
import numpy as np
from ratio_report import signed, balance, summary, compare
from spin_count import count
from stress import coordinates
from frozen import digest, base
from exchange import accept

keys = [f"trajectory-{j:03d}" for j in range(0, 320, 40)]


def data():
    h = dict(np.load("trajectory-launch.npz"))
    gate = json.loads(Path("native.json").read_text())
    assert str(h["sha"]) == gate["trial"] == digest(base / "fcc/robust.npz")
    assert gate["passed"] and str(h["binary"]) == gate["binary"]
    assert int(h["seed"]) == 1363062 and h["errors"].max() < 1e-6
    eligible = [x for x in h["trials"] if x[1] >= 0.4]
    best = max(eligible, key=lambda t: t[2])[0] if eligible else 1.1
    assert best == h["width"]
    np.testing.assert_allclose(h["fork"][:, 0], h["logs"][-1], rtol=0, atol=1e-7)
    np.testing.assert_array_equal(h["widths"], np.load("launch.npz")["widths"])
    a = [dict(np.load(k + ".npz")) for k in keys]
    for k, b in zip(keys, a):
        assert str(b["first"]) == str(int(k[-3:])) and int(b["seed"]) == 1363062
        assert b["fields"].shape == (2, 40, 16, 4) and b["ham"].shape == (40, 16, 7)
    hashes = [str(x["positions"]) for x in a]
    assert len(set(hashes)) == 8
    f, t, ac = [
        np.concatenate([b[k] for b in a], axis=1)
        for k in ["fields", "seconds", "accept"]
    ]
    draws = np.concatenate([b["ham"] for b in a])
    assert np.isfinite(f).all() and np.isfinite(draws).all() and (t > 0).all()
    assert (abs(f[:, :, :, [1, 3]]) == 1).all()
    width, old, new, loga, u, y, m = draws.transpose(2, 0, 1)
    assert ((width >= 0.9 * best) & (width <= 1.1 * best) & (u <= 0) & (m >= 0)).all()
    np.testing.assert_array_equal(accept(0 * loga, loga / 2, u), y)
    np.testing.assert_allclose(old[1:], f[1, :-1, :, 0], atol=1e-7, rtol=0)
    np.testing.assert_allclose(old[0], h["fork"][:, 0], atol=1e-7, rtol=0)
    np.testing.assert_array_equal(ac[1, :, 0], y.mean(1))
    return h, f, t.sum(1), ac, draws, hashes


def select():
    h, f, _, _, _, hashes = data()
    spin = np.load("spin.npz")
    D = []
    X = []
    for k in keys:
        x = coordinates(k)
        D.append(count(x, spin["box"], spin["points"], 85))
        X.append(x)
    ix = abs(signed(f) - 1).reshape(2, -1).argmax(1)
    z = np.concatenate(X, axis=1).reshape(2, -1, 408)[np.arange(2), ix]
    np.savez_compressed(
        "trajectory-extreme.npz",
        index=ix,
        x=z,
        d=np.concatenate(D, axis=1),
        hashes=hashes,
    )


def run():
    h, f, t, ac, draws, hashes = data()
    a = np.load("trajectory-extreme.npz")
    np.testing.assert_array_equal(hashes, a["hashes"])
    d = a["d"]
    r = signed(f)
    assert d.shape == r.shape
    launch = float(h["seconds"])
    cal = float(h["cal_seconds"])
    speed = compare(*r, t)
    means = {
        k: balance(*v) for k, v in [("ratio", r), ("log", f[:, :, :, 0]), ("spin", d)]
    }
    out = dict(
        launch_seconds=launch,
        calibration_seconds=cal,
        launch_low=(h["logs"][[20, 22]] < -200).sum(1).tolist(),
        seconds=t.tolist(),
        speed=speed,
        calibration=h["trials"].tolist(),
        width=float(h["width"]),
        reverse=h["errors"].tolist(),
        with_overhead=compare(*r, t + launch / 2 + np.array([0, cal])),
        means=means,
        accepted=int(draws[:, :, 5].sum()),
        mean_jump=float((draws[:, :, 5] * draws[:, :, 6]).mean()),
        acceptance=ac.mean(1).tolist(),
        leave_one_out=[compare(*(np.delete(r, i, axis=2)), t) for i in range(16)],
    )
    for i, k in enumerate(["swap", "trajectory"]):
        x = r[i]
        out[k] = dict(
            ratio=summary(x),
            log=summary(f[i, :, :, 0]),
            spin=summary(d[i]),
            low=int((f[i, :, :, 0] < -200).sum()),
            relative_flips=int((x < 0).sum()),
            halves=[summary(z) for z in np.split(x, 2)],
            first_last={
                name: balance(*np.split(z, 2))
                for name, z in [("ratio", x), ("log", f[i, :, :, 0]), ("spin", d[i])]
            },
            rhat_prefix={
                str(n): summary(x[:n])["rhat"] for n in (64, 128, 160, 192, 256, 320)
            },
        )
    out["gates"] = dict(
        speed=bool(speed["bulk_per_second"] >= 1.5),
        ratio_improves=bool(speed["rhat_drop"] > 0),
        balance=all(abs(v["z"]) < 3 for v in means.values()),
        launch=sum(out["launch_low"]) == 0,
    )
    out["useful_before_probes"] = all(out["gates"].values())
    out["ratio_threshold"] = bool(out["trajectory"]["ratio"]["rhat"] < 1.01)
    return out


if __name__ == "__main__":
    if "--select" in sys.argv:
        select()
    out = run()
    print(out["gates"], out["speed"], out["means"])
    Path("trajectory.json").write_text(
        json.dumps(out, allow_nan=False, indent=2) + "\n"
    )
