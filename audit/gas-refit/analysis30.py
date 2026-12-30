"""Recompute all contrasts from per-observation data, with no fitted-state code needed."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from fcc_report import concentration
from qrec_verify import stats
from qrec_verify.molecule import kinetic_estimators_gate
from report import estimate, means, parent
from sensitivity import check, influence


def content(path):
    return json.loads(Path(path).read_text())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def contrasts(e, l, k, s, contrasts, names, details):
    # Each vector has coefficients adding to zero. Sign of gain is old minus new.
    if not np.isfinite([e, l, k, s]).all() or (abs(s) != 1).any() or (s[0] != 1).any():
        raise ValueError("invalid samples")
    n = e.shape[1]
    arrays = (e, l, k, s)

    def statistic(z):
        a = estimate(*z)
        a[:, :2] += z[0][0].mean()
        return a

    score = statistic(arrays)
    jack = np.stack([statistic([np.delete(z, i, axis=1) for z in arrays]) for i in range(n)])

    def se(y):
        return y.std(axis=0) * np.sqrt(n - 1)

    errors = se(jack)
    r = influence(e, l, s)[0]
    out = {}
    for name, weights in contrasts.items():
        c = np.asarray(weights)
        assert c.sum() == 0
        diff = c @ score[:, :2]
        omit = c @ jack[:, :, :2]
        u = se(omit)
        a = dict(
            raw=diff[0],
            se=u[0],
            adjusted=diff[1],
            adjusted_se=u[1],
            max_chain_shift=abs(omit[:, 0] - diff[0]).max(),
        )
        if details:
            a["influence"] = check(np.einsum("i,ict->ct", c, r))
        out[name] = a
    out["states"] = {}
    for i, name in enumerate(names):
        q = s[i] * np.exp(l[i] - l[0] - np.max(l[i] - l[0]))
        out["states"][name] = dict(
            energy=score[i, 0],
            se=errors[i, 0],
            kinetic_gap=score[i, 3],
            kinetic_se=errors[i, 3],
            flips=int((s[i] < 0).sum()),
            **concentration(q.T),
        )
    return out


def splits(rows, sg, names, matrix, bcc):
    e, l, t, g = rows.transpose(3, 0, 2, 1)
    s = sg.transpose(0, 2, 1)
    h = e.shape[-1] // 2
    n = e.shape[1] // 2
    cuts = [
        ("all", slice(None), slice(None)),
        ("early", slice(None), slice(h)),
        ("late", slice(None), slice(h, None)),
    ]
    if bcc:
        cuts.extend(
            [("ordered", slice(n), slice(None)), ("uniform", slice(n, None), slice(None))]
        )
    return {
        key: contrasts(*(v[:, i, j] for v in (e, l, t - g, s)), matrix, names, key == "all")
        for key, i, j in cuts
    }


def bcc():
    meta = content("train100.json")
    assert meta["seed"] == 1006401
    order = ["joint", "matched", "motion"]
    fingerprints = [sha(k + ".npz") for k in order]
    assert fingerprints == [meta["arms"][k]["sha256"] for k in order]
    b = dict(np.load("sampler.npz", allow_pickle=False))
    assert int(b["seed"]) == 1006404 and len(set(b["hashes"])) == 8
    pieces = []
    for i in range(0, 256, 32):
        block = dict(np.load(f"joint-{i:03}.npz", allow_pickle=False))
        assert int(block["first"]) == i and str(block["positions"]) == b["hashes"][i // 32]
        assert block["names"].tolist() == order and block["sha"].tolist() == fingerprints
        pieces.append(block)
    b["rows"] = np.concatenate([v["base"] for v in pieces])
    ref = parent(b)
    assert b["rows"].shape == (256, 48, 5)
    r = np.concatenate(
        [b["rows"][None, :, :, :4], np.concatenate([v["rows"] for v in pieces], axis=1)]
    )
    sg = np.concatenate(
        [np.ones((1, 256, 48)), np.concatenate([v["signs"] for v in pieces], axis=1)]
    )
    assert r.shape == (4, 256, 48, 4) and sg.shape == r.shape[:3]
    contrasts = dict(
        joint=[1, -1, 0, 0],
        matched=[1, 0, -1, 0],
        motion=[1, 0, 0, -1],
        joint_over_matched=[0, -1, 1, 0],
        joint_over_motion=[0, -1, 0, 1],
    )
    out = splits(r, sg, ["parent"] + order, contrasts, True)
    c = ref["combined"]
    ref["baseline_z"] = abs(c["energy"][0] + 7696.383) / np.hypot(c["energy"][1], 0.063)
    out["sampler"] = ref
    out["seconds"] = np.sum([v["seconds"] for v in pieces], axis=0).tolist()
    out["elapsed"] = float(sum(v["elapsed"] for v in pieces))
    out["control"] = bool(
        ref["baseline_z"] < 3
        and ref["start_z"] < 3
        and c["kinetic"]["status"] == "pass"
        and c["diagnostics"]["status"] in ("pass", "warn")
    )
    a = out["all"]["joint"]
    out["gain_gate"] = bool(
        out["control"]
        and a["raw"] > max(0.03, 3 * a["se"])
        and min(out[k]["joint"]["raw"] for k in ("ordered", "uniform")) > 0
        and out["all"]["joint_over_matched"]["raw"] > 0
    )
    return out


def direct():
    b = dict(np.load("direct-sampler.npz", allow_pickle=False))
    assert int(b["seed"]) == 1006405 and len(set(b["hashes"])) == 5
    trial = sha("joint.npz")
    assert trial == "27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2"
    parts = []
    for i in range(0, 320, 64):
        d = dict(np.load(f"back-{i:03}.npz", allow_pickle=False))
        assert (
            str(d["sha"]) == trial
            and int(d["first"]) == i
            and str(d["positions"]) == b["hashes"][i // 64]
        )
        parts.append(d)
    b["rows"] = np.concatenate([d["trial"] for d in parts])
    assert b["rows"].shape == (320, 64, 5)
    r = np.stack([b["rows"][:, :, :4], np.concatenate([d["rows"] for d in parts])])
    sg = np.stack([np.ones((320, 64)), np.concatenate([d["signs"] for d in parts])])
    report = parent(b)
    out = splits(r, sg, ["candidate", "parent"], dict(gain=[-1, 1]), True)
    out["sampler"] = report
    out["seconds"] = float(sum(d["seconds"] for d in parts))
    state = out["all"]["states"]["parent"]
    out["baseline_z"] = abs(state["energy"] + 7696.383) / np.hypot(state["se"], 0.063)
    c = report["combined"]
    out["control"] = bool(
        report["start_z"] < 3
        and out["baseline_z"] < 3
        and c["kinetic"]["status"] == "pass"
        and abs(state["kinetic_gap"]) < 3 * state["kinetic_se"]
        and c["diagnostics"]["status"] in ("pass", "warn")
    )
    v = out["all"]["gain"]
    out["gain_gate"] = bool(
        out["control"]
        and v["raw"] > max(0.03, 3 * v["se"])
        and min(out[k]["gain"]["raw"] for k in ("ordered", "uniform")) > 0
    )
    return out


def fcc():
    data = dict(np.load("reverse.npz", allow_pickle=False))
    assert (
        int(data["seed"]) == 1363003
        and sha("refit.npz") == str(data["sha"]) == content("bounded.json")["sha256"]
    )
    v = data["rows"]
    assert v.shape == (2, 64, 24, 5) and (abs(v[:, :, :, 2]) == 1).all()
    r = v[:, :, :, [0, 1, 3, 4]]
    sg = v[:, :, :, 2] * v[0, :, :, 2]
    out = splits(r, sg, ["candidate", "parent"], dict(gain=[-1, 1]), False)
    e, l, t, g = r[0].transpose(2, 1, 0)
    diag = stats.diagnose(e, l).to_dict()
    for k, x in diag["values"].items():
        if isinstance(x, float) and not np.isfinite(x):
            diag["values"][k] = None
    kin = kinetic_estimators_gate(t, g)
    cond = data["condition"]
    assert cond.shape == (2, 64, 24) and np.isfinite(cond).all()
    out["sampler"] = dict(
        seed=int(data["seed"]),
        energy=means(e),
        accept=data["accept"].mean(0).tolist(),
        tau=float(data["warm"][-1, 0]),
        diagnostics=diag,
        kinetic=kin,
        max_condition=cond.max(axis=(1, 2)).tolist(),
        n_at_risk=(cond >= 1000).sum((1, 2)).tolist(),
        **{k: float(data[k]) for k in ["sampling_seconds", "energy_seconds", "elapsed"]},
    )
    a = out["all"]["states"]["parent"]
    out["baseline_z"] = abs(a["energy"] + 22654.98) / np.hypot(a["se"], 0.63)
    out["control"] = bool(
        out["baseline_z"] < 3
        and abs(a["kinetic_gap"]) < 3 * a["kinetic_se"]
        and kin["status"] == "pass"
        and diag["status"] in ("pass", "warn")
    )
    v = out["all"]["gain"]
    out["gain_gate"] = bool(out["control"] and v["raw"] > max(0.5, 3 * v["se"]))
    return out


if __name__ == "__main__":
    family = sys.argv[1]
    result = {"bcc": bcc, "fcc": fcc, "direct": direct}[family]()
    print("controls", result["control"], "gain gate", result["gain_gate"])
    for k, d in result["all"].items():
        if k != "states":
            print(
                k,
                d["raw"],
                d["se"],
                d["adjusted"],
                d["adjusted_se"],
                d["influence"]["hill_sqrt_n"],
            )
    Path(family + ".json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
