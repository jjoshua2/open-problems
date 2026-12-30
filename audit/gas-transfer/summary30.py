"""Analysis using only the small time series and the earlier public archive."""

import json
import sys
from pathlib import Path
import numpy as np
from report import parent, estimate
from sensitivity import check, influence

here = Path(__file__).resolve().parent
matrix = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, -1], [1, -1, 0], [1, -1, -1]])
keys = ["full", "amplitude", "move", "adding_amplitude", "adding_move", "interaction"]


def compare(e, l, kin, sg):
    args = e, l, kin, sg
    n = e.shape[1]
    values = estimate(*args)
    leave = np.stack([estimate(*(np.delete(z, i, axis=1) for z in args)) for i in range(n)])
    gains = -matrix @ values[1:, :2]
    deletion = -matrix @ leave[:, 1:, :2]
    err = deletion.std(axis=0) * np.sqrt(n - 1)
    shifts = abs(deletion - gains).max(axis=0)
    se = leave.std(axis=0) * np.sqrt(n - 1)
    return {
        **{
            k: dict(raw=g[0], se=u[0], adjusted=g[1], adjusted_se=u[1], max_delete_shift=s[0])
            for k, g, u, s in zip(keys, gains, err, shifts, strict=True)
        },
        "states": {
            k: dict(kinetic_gap=v[3], kinetic_se=u[3], weight_fraction=v[4], overlap=v[5])
            for k, v, u in zip(keys[:3], values[1:], se[1:], strict=True)
        },
    }


def archive():
    with np.load("base100.npz", allow_pickle=False) as b:
        assert b["rows"].shape == (256, 48, 5)
        meta = {k: b[k] for k in b.files if k not in ("x", "rows")}
        meta["order"] = b["rows"][:, :, 4]
        import hashlib

        hashes = []
        for i in range(0, 256, 32):
            y = b["x"][i : i + 32]
            with np.load(f"factor100-{i:03}.npz") as subset:
                hashes.append(hashlib.sha256(y.tobytes()).hexdigest())
                assert str(subset["positions"]) == hashes[-1]
                np.testing.assert_array_equal(
                    subset["rows"][:, 0], b["rows"][i : i + 32, :, :4]
                )
        np.savez_compressed("order100.npz", **meta, hashes=hashes)


def generate(rs):
    steps, n, seed = (256, 48, 1006401) if rs == 100 else (192, 32, 8064201)
    blocks = []
    for i in range(0, steps, 32):
        with np.load(f"factor{rs}-{i:03}.npz", allow_pickle=False) as f:
            assert int(f["first"]) == i and int(f["seed"]) == seed and int(f["rs"]) == rs
            blocks.append(dict(f))
    hashes = [str(f["positions"]) for f in blocks]
    assert len(set(hashes)) == len(hashes)
    rows = np.concatenate([f["rows"] for f in blocks])
    phase = np.concatenate([f["phase"] for f in blocks])
    assert rows.shape == (steps, 4, n, 4) and phase.shape == (steps, n)
    assert np.isfinite(rows).all() and (abs(phase) == 1).all()
    e, l, t, g = rows.transpose(3, 1, 2, 0)
    sg = np.ones_like(e)
    sg[1] = sg[3] = phase.T
    errors = np.concatenate([f["errors"] for f in blocks])
    assert abs(errors).max() < 1e-5
    a = dict(
        rs=rs,
        chains=n,
        steps=steps,
        seed=seed,
        flips=int((phase < 0).sum()),
        checks=len(errors),
        max_abs_error=abs(errors).max(0).tolist(),
        mean_error=errors.mean(0).tolist(),
        max_log_gap=float(max(f["max_log_gap"] for f in blocks)),
        seconds=np.sum([f["seconds"] for f in blocks], axis=0).tolist(),
    )
    if rs == 100:
        b = dict(np.load("order100.npz", allow_pickle=False))
        assert hashes == b["hashes"].tolist()
        b["rows"] = np.concatenate([rows[:, 0], b["order"][:, :, None]], axis=2)
        a["parent"] = parent(b)
        c = a["parent"]["combined"]
        mean, err = c["energy"]
        a["baseline_z"] = abs(mean + 7696.383) / np.hypot(err, 0.063)
    else:
        previous = here.parent / "bcc64"
        with np.load(previous / "test-fourth.npz") as y, np.load(previous / "series.npz") as z:
            np.testing.assert_array_equal(rows[:, 0], z["rows"][:, 1::2, :4])
            np.testing.assert_array_equal(rows[:, 1], y["rows"])
            np.testing.assert_array_equal(phase, y["phase"])
    for label, h, j in [
        ("all", slice(None), slice(None)),
        ("ordered", slice(n // 2), slice(None)),
        ("uniform", slice(n // 2, None), slice(None)),
        ("early", slice(None), slice(steps // 2)),
        ("late", slice(None), slice(steps // 2, None)),
    ]:
        a[label] = compare(*(z[:, h, j] for z in (e, l, t - g, sg)))
    raw, _ = influence(e, l, sg)
    a["stability"] = {
        k: check(z)
        for k, z in zip(keys, np.einsum("ij,jct->ict", -matrix, raw[1:]), strict=True)
    }
    for k in keys:
        m = a["all"][k]
        print(
            rs,
            k,
            m["raw"],
            m["se"],
            m["adjusted"],
            m["adjusted_se"],
            a["stability"][k]["hill_sqrt_n"],
        )
    Path(f"summary{rs}.json").write_text(json.dumps(a, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    if "--archive" in sys.argv:
        archive()
    generate(int(sys.argv[1]))
