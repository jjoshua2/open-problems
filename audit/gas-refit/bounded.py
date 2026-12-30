"""Bound the fit in wavefunction space and reject ill-conditioned FCC lifts."""

import hashlib
import json
from pathlib import Path

import numpy as np
from fcc_report import concentration
from scipy.optimize import minimize

old = Path(__file__).resolve().parents[1] / "gas-transfer" / "fcc"
limits = np.array([1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4])


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def metrics(r):
    c = concentration(r)
    c.update(
        low=float(r.min()), high=float(r.max()), rms=float(np.mean((r - 1) ** 2) ** 0.5)
    )
    c["passes"] = bool(
        c["low"] >= 0.8
        and c["high"] <= 1.2
        and c["rms"] <= 0.03
        and c["signed_overlap"] > 0.999
        and c["weight_count"] > 0.98 * r.size
        and c["max_share"] < 0.01
    )
    return c


def trust(P, H, q):
    """Minimize a regularized Rayleigh quotient in scaled response coordinates."""
    current = np.r_[1.0, q]
    np.testing.assert_allclose(P @ current, 1, atol=1e-10, rtol=0)
    e0 = H @ current
    X = P[:, 1:]
    scale = np.sqrt(np.mean(X * X, 0))
    if (scale < 1e-12).any():
        raise ValueError("unresolved coefficient")
    X = X / scale
    Y = (H[:, 1:] - e0.mean() * P[:, 1:]) * (1e6 / 136) / scale
    bias = (e0 - e0.mean()) * (1e6 / 136)

    def obj(u):
        r = 1 + X @ u
        h = bias + Y @ u
        gain = (r @ h) / (r @ r)
        g = (X.T @ h + Y.T @ r - 2 * gain * (X.T @ r)) / (r @ r)
        # The penalty is in microHa/e in response coordinates.
        return gain + 10 * (u @ u), g + 20 * u

    def c(u):
        z = X @ u
        return np.r_[1 - np.mean(z * z) / 0.0299**2, 0.199 - z, 0.199 + z]

    def jac(u):
        return np.vstack([-2 * (X.T @ (X @ u)) / len(X) / 0.0299**2, -X, X])

    ans = minimize(
        obj,
        np.zeros(len(q)),
        jac=True,
        method="SLSQP",
        constraints=dict(type="ineq", fun=c, jac=jac),
        options=dict(ftol=1e-10, maxiter=1000),
    )
    if not ans.success:
        raise RuntimeError(ans.message)
    v = np.r_[1.0, q + ans.x / scale]
    r = P @ v
    if not metrics(r)["passes"]:
        raise ValueError("fit outside trust limits")
    return v, dict(
        training_gain=float((e0.mean() - (r @ (H @ v)) / (r @ r)) * 1e6 / 136),
        iterations=int(ans.nit),
        penalty=float(10 * ans.x @ ans.x),
        **metrics(r),
    )


def condition(q, deriv):
    """Ratio of sum of component magnitudes to magnitude of the lift bracket."""
    terms = deriv * q.ravel()
    return abs(1 - terms.sum(1)) + abs(terms).sum(1)


def inspect(E, p, x):
    l, s, _, o = E.run(p, x, 2)
    k = condition(p["cq"], o[:, E.where["cq"]])
    _, _, _, lap, g2 = E.energy(p, x[:3])
    assert (abs(s) == 1).all() and np.isfinite(l).all()
    return dict(
        condition=k.tolist(),
        gradient_kinetic=(g2 * 1e6 / (2 * 30**2 * 136)).tolist(),
        safe=bool(np.isfinite(k).all() and k.max() < 1000),
    )


def main():
    from engine import Engine
    from states30 import load

    I, m = load(30)
    p = m["parent"]
    E = Engine(I, p, "double")
    probe = json.loads(Path("probe.json").read_text())
    assert probe["passed"] and probe["binary"] == digest(E.lib._name)
    a = dict(np.load(old / "basis.npz"))
    assert int(a["seed"]) == 1363001 and a["P"].shape == (160, 13)
    np.testing.assert_array_equal(a["q"], p["cq"].ravel())
    bad = dict(np.load(old / "refit.npz"))
    np.testing.assert_array_equal(a["v"][1:], bad["cq"].ravel())
    x = np.load(old / "known136.npz")["x"]
    guard = json.loads((old / "check-refit.json").read_text())
    assert guard["positions_sha256"] == hashlib.sha256(x[:3].tobytes()).hexdigest()
    assert not (np.abs(guard["errors"]["refit"]) < limits).all()
    before = inspect(E, bad, x)
    before["fit"] = metrics(a["P"] @ a["v"])
    assert not before["safe"] and not before["fit"]["passes"]
    control = inspect(E, p, x)
    assert control["safe"]
    v, fit = trust(a["P"], a["H"], a["q"])
    trial = {**p, "cq": v[1:].reshape(p["cq"].shape)}
    check = inspect(E, trial, x)
    assert check["safe"]
    np.savez_compressed("refit.npz", **trial)
    out = dict(
        parent=control,
        rejected=before,
        bounded=check,
        fit=fit,
        sha256=digest("refit.npz"),
        source=digest(old / "basis.npz"),
    )
    Path("bounded.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(out["fit"], out["bounded"], flush=True)


if __name__ == "__main__":
    main()
