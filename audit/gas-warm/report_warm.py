"""Predeclared FCC rates, paired differences and uncertainty by common start."""

from pathlib import Path
import json
import numpy as np
from qrec_verify import stats
from qrec_verify.molecule import kinetic_estimators_gate
from analysis30 import splits
from report import means
from controls import plan, analyze, two_arm, efficiency
from frozen import terms, base, digest


def difference(x):
    n = len(x)
    sd = float(x.std(ddof=1) / np.sqrt(n))
    return dict(
        delta=float(x.mean()),
        se=sd,
        z=float(x.mean() / sd) if sd > 0 else None,
        positive=int((x > 0).sum()),
        negative=int((x < 0).sum()),
        tied=int((x == 0).sum()),
    )


def rates(hit):
    early = hit[:8].mean(0)
    late = hit[8:].mean(0)
    means = hit.mean(0)
    return dict(
        early=int(hit[:8].sum()),
        late=int(hit[8:].sum()),
        rate=[float(early.mean()), float(late.mean())],
        n_chains=[int((early > 0).sum()), int((late > 0).sum())],
        total_by_step=hit.sum(1).tolist(),
        total_by_start=hit.sum(0).tolist(),
        max_chain_share=float(hit.sum(0).max() / hit.sum()) if hit.any() else None,
        early_minus_late=difference(early - late),
        overall=means.tolist(),
    )


def compare_hits(h1, h2):
    a, b = rates(h1), rates(h2)
    # Positive contrasts mean more events with the short warm-up.
    return dict(
        short=a,
        long=b,
        short_minus_long=difference(h1.mean(0) - h2.mean(0)),
        early_short_minus_long=difference(h1[:8].mean(0) - h2[:8].mean(0)),
        change_in_excess=difference(
            (h1[:8].mean(0) - h1[8:].mean(0)) - (h2[:8].mean(0) - h2[8:].mean(0))
        ),
    )


def arm(rows, cal):
    e, l, s, t, g = rows[0].transpose(2, 1, 0)
    diag = stats.diagnose(e, l).to_dict()
    for k, v in diag["values"].items():
        if isinstance(v, float) and not np.isfinite(v):
            diag["values"][k] = None
    kin = kinetic_estimators_gate(t, g)
    mu, sigma = means(e)
    z = abs(mu + 22654.98) / np.hypot(sigma, 0.63)
    r = rows[:, :, :, [0, 1, 3, 4]]
    sg = rows[:, :, :, 2] * rows[0, :, :, 2]
    report = splits(r, sg, ["parent", "robust"], dict(gain=[1, -1]), False)
    trial = report["all"]["states"]["robust"]
    sig = sg[1]
    controls = analyze(r[0], r[1], sig, cal)
    gain = report["all"]["gain"]
    np.testing.assert_allclose(
        [gain["raw"], gain["se"]],
        [controls["raw"]["value"], controls["raw"]["se"]],
        atol=1e-9,
        rtol=0,
    )
    _, influence, _ = terms(*r, sig, -1, cal["scale"])
    loc = np.unravel_index(np.argmax(abs(influence)), influence.shape)
    rt = np.array(controls["raw"]["jack"])
    out = dict(
        parent=[mu, sigma],
        z=z,
        diagnostics=diag,
        kinetic=kin,
        passed=bool(
            z < 3
            and diag["status"] in ("pass", "warn")
            and kin["status"] == "pass"
            and abs(trial["kinetic_gap"]) < 3 * trial["kinetic_se"]
        ),
        contrasts=report,
        controls=controls,
        max_event=dict(
            step=int(loc[0]),
            chain=int(loc[1]),
            log=float(l.T[loc]),
            energy=float(e.T[loc]),
            contribution=float(influence[loc] / influence.size),
            without_chain=rt[loc[1]],
        ),
        min_log_by_step=l.min(0).tolist(),
        low_starts=(l[:, 0] < -200).nonzero()[0].tolist(),
    )
    return out, influence


def run():
    data = dict(np.load("paired.npz"))
    assert int(data["seed"]) == 1363021
    assert str(data["sha"]) == digest(base / "fcc/robust.npz")
    assert (
        str(data["binary"])
        == json.loads((base / "fcc/probe.json").read_text())["binary"]
    )
    assert data["rows"].shape == (2, 2, 32, 24, 5)
    assert (abs(data["rows"][:, :, :, :, 2]) == 1).all()
    assert np.isfinite(data["condition"]).all() and np.isfinite(data["rows"]).all()
    assert (data["adapt"][19:, 0] == data["adapt"][19, 0]).all()
    assert np.isfinite(data["warm"]).all() and data["warm"].shape == (60, 24)
    cal = plan("fcc")
    short, x = arm(data["rows"][:, 0], cal)
    long, y = arm(data["rows"][:, 1], cal)
    p, q = data["rows"]
    energy = abs(p[:, :, :, 0] - cal["energy_center"]) > cal["energy_p95"]
    starts = two_arm(short["controls"], long["controls"])
    wall = float(data["sampling"] + data["score_seconds"].sum())
    both = {
        k: dict(variance_ratio=(v["shared_se"] / starts["raw"]["shared_se"]) ** 2)
        for k, v in starts.items()
        if k != "raw"
    }
    out = dict(
        short=short,
        long=long,
        paired_starts=starts,
        influence=compare_hits(
            abs(x) > cal["influence_p95"], abs(y) > cal["influence_p95"]
        ),
        energy=compare_hits(*energy),
        low=compare_hits(*(p[:, :, :, 1] < -200)),
        timings=efficiency("fcc", wall, both),
        extension=float(data["extension"]),
        burn=float(data["burn"]),
        sampling=float(data["sampling"]),
        score=data["score_seconds"].tolist(),
        max_condition=data["condition"].max(axis=(0, 2, 3)).tolist(),
        accept=data["accept"].mean(1).tolist(),
        tau=float(data["adapt"][-1, 0]),
        endpoints=[
            dict(
                moves=(i + 1) * 10,
                below=int((data["warm"][i] < -200).sum()),
                min=float(data["warm"][i].min()),
                median=float(np.median(data["warm"][i])),
            )
            for i in [9, 19, 29, 39, 49, 59]
        ],
        stale_blocks=data["still"].sum(0).tolist(),
        repeats=data["repeat"].sum((1, 2)).tolist(),
    )
    return out


if __name__ == "__main__":
    v = run()
    Path("warm.json").write_text(json.dumps(v, indent=2, allow_nan=False) + "\n")
    for key in ["short", "long"]:
        a = v[key]
        print(key, a["passed"], a["parent"], a["diagnostics"]["status"], a["max_event"])
        print("early-late", v["influence"][key]["early_minus_late"])
