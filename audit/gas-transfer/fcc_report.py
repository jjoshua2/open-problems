"""Reproduce the fit and the independent, untrimmed FCC screen. Positive gain is lower."""

import json
from pathlib import Path

import numpy as np
import scipy.linalg
from qrec_verify import stats
from qrec_verify.molecule import kinetic_estimators_gate
from report import means, paired
from sensitivity import check, influence


def solve(P, H, q):
    now = np.r_[1.0, q]
    A = P.T @ P / len(P)
    B = P.T @ H / len(P)
    B -= (now @ B @ now / (now @ A @ now)) * A
    sc = np.sqrt(np.diag(A))
    A = A / sc / sc[:, None]
    B = (B + B.T) / 2 / sc / sc[:, None]
    v = scipy.linalg.eigh(B, A + 1e-3 * np.eye(len(A)))[1][:, 0] / sc
    return v / v[0]


def control(rows):
    assert rows.shape == (32, 16, 5)
    e, l, s, t, g = rows.transpose(2, 1, 0)
    assert (abs(s) == 1).all() and np.isfinite(rows).all()
    diag = stats.diagnose(e, l).to_dict()
    for k, v in diag["values"].items():
        if isinstance(v, float) and not np.isfinite(v):
            diag["values"][k] = None
    kin = kinetic_estimators_gate(t, g)
    mu, se = means(e)
    z = float(abs(mu + 22654.98) / np.hypot(se, 0.63))
    passed = z < 3 and kin["status"] == "pass" and diag["status"] in ("pass", "warn")
    out = dict(
        energy=[mu, se],
        baseline_z=z,
        diagnostics=diag,
        kinetic=kin,
        passed=passed,
        halves=[means(a) for a in np.split(e, 2, axis=1)],
    )
    Path("control.json").write_text(json.dumps(out, allow_nan=False, indent=2) + "\n")
    return out


def concentration(r):
    """How much of the estimated norm comes from a single configuration?"""
    r = np.asarray(r).ravel()
    w = r * r / (r @ r)
    return dict(
        max_share=float(w.max()),
        weight_count=float(1 / (w @ w)),
        signed_overlap=float(r.mean() / np.sqrt((r * r).mean())),
        max_share_row=int(w.argmax()),
    )


def report():
    test = dict(np.load("test.npz", allow_pickle=False))
    c = control(test["parent"])
    if "trial" not in test:
        print("Control only", c["energy"], c["passed"])
        return
    assert c["passed"] and int(test["seed"]) == 1363002
    b = dict(np.load("basis.npz", allow_pickle=False))
    assert int(b["seed"]) == 1363001 and str(test["positions"]) != str(b["positions"])
    P, H, q = b["P"], b["H"], b["q"]
    assert P.shape == H.shape == (160, 13)
    now = np.r_[1.0, q]
    np.testing.assert_allclose(P @ now, 1.0, rtol=0, atol=1e-10)
    np.testing.assert_allclose(H @ now, b["energy"], rtol=0, atol=1e-10)
    v = solve(P, H, q)
    np.testing.assert_allclose(v, b["v"], rtol=1e-6, atol=1e-7)
    np.testing.assert_array_equal(b["v"][1:], np.load("refit.npz")["cq"].ravel())
    assert (abs(b["residual"]) < [1e-7, 1e-4]).all() and b["errors"][:, 1].max() < 1e-7

    def energy(u):
        r = P @ u
        return (r @ (H @ u)) / (r @ r) * 1e6 / 136

    e, l, s, t, g = np.stack([test["parent"], test["trial"]]).transpose(3, 0, 2, 1)
    assert np.isfinite([e, l, s, t, g]).all() and (abs(s) == 1).all()
    sg = s * s[0]
    d = dict(
        elapsed=float(test["elapsed"]),
        fit_gain=energy(now) - energy(v),
        fit_norm=concentration(P @ v),
        test_norm=concentration(sg[1].T * np.exp((l[1] - l[0]).T)),
        fit_flips=int((P @ v < 0).sum()),
        test_flips=int((sg < 0).sum()),
        residual=abs(b["residual"]).max(0).tolist(),
        max_log_diff=float(abs(l[1] - l[0]).max()),
    )
    for label, j in [("all", slice(None)), ("early", slice(0, 16)), ("late", slice(16, None))]:
        a = paired(e[:, :, j], l[:, :, j], (t - g)[:, :, j], sg[:, :, j])
        v, se = a["delta"][1], a["se"][1]
        d[label] = dict(
            raw=-v[0],
            se=se[0],
            adjusted=-v[1],
            adjusted_se=se[1],
            kinetic_gap=v[3],
            kinetic_se=se[3],
            weight_fraction=v[4],
            overlap=v[5],
            max_delete_shift=a["max_delete_shift"][1][0],
        )
    d["stability"] = check(influence(e, l, sg)[0][1])
    print("train", d["fit_gain"], "test", d["all"])
    Path("summary30.json").write_text(json.dumps(d, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    report()
