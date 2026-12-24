"""Translation-invariant charge/spin and disjoint-bond controls on fresh banks."""

import itertools
import sys

import numpy as np
from run import State, read, save
from scipy.special import jv


def free(n, tw, B, g):
    # Same inversion pairs and tie breaking as the historical 64 parent.
    grid = np.array(list(itertools.product(range(-14, 15), repeat=2)))
    if n == 64:
        a = np.array(list(itertools.product(range(7), range(-6, 7))))
        k = a[
            np.argsort(np.round((((a + [0.5, 0]) @ B) ** 2).sum(1), 10), kind="stable")[
                :16
            ]
        ]
        k = np.r_[k, -k - [1, 0]]
    else:
        e = np.linalg.norm((grid + np.array([1, tw]) * 0.5) @ B, axis=1)
        ids = e.argsort()
        assert e[ids[64]] - e[ids[63]] > 1e-7
        k = grid[ids[:64]]
    # Occupied/vacant indicator contraction, cross-check the repository implementation.
    from pathlib import Path

    code = Path("lowq/exchange_cov.py").read_text()
    env = dict(np=np, product=itertools.product)
    exec(code[code.index("def covariance") : code.index("def report")], env)
    C, S = env["covariance"](k, g, g)
    assert abs(C - C.T).max() < 1e-13
    return C, S, env["validate"]()["error"]


def report(key, spec=None, omit_stripe=False, slope=None, samples=40, omit_axis=None):
    if spec is None:
        spec = read("release/data/" + key)["spec"]
    n = spec["n"]
    m = n // 2
    tw = spec["tw"]
    s = State(n, tw=tw)
    B = np.linalg.inv(s.L.T) * 2 * np.pi
    b = 2 * np.pi * np.linalg.inv(s.unit.T)
    grid = np.array(
        [z for z in itertools.product(range(-15, 16), repeat=2) if z > (0, 0)]
    )
    g = grid[np.linalg.norm(grid @ B, axis=1) < 3]
    k = g @ B
    q = np.linalg.norm(k, axis=1)
    C, S, err = free(n, tw, B, g)
    v = (
        -2
        / n
        * 48
        * jv(6, 3.6 * q)
        / (q**4 * 1.8**2 * 0.75**3)
        * np.exp(2j * (np.angle(k[:, 0] + 1j * k[:, 1]) + np.pi / 6))
    )
    if omit_axis is not None:
        assert not omit_stripe
        target = np.asarray(omit_axis) @ b
        mask = np.linalg.norm(k[:, None] - np.array([target, -target]), axis=2)
        mask = mask.min(axis=1) < 1e-8
        assert mask.sum() == 1
        v[mask] = 0
    if omit_stripe:
        # Suppress all three symmetry-related stripe wavevectors in the bond
        # kernel only. Retain the independent measurement at the chosen axis.
        star = np.vstack([b, b.sum(0)]) / 2
        dist = np.linalg.norm(k[:, None] - np.vstack([star, -star]), axis=2)
        mask = dist.min(axis=1) < 1e-8
        assert mask.sum() == 3
        v[mask] = 0
    ks = np.vstack([k[q < q.min() + 1e-8], b[0] / 2, b[0], b[1], b.sum(0)])
    assert abs(ks @ np.linalg.inv(B) - np.rint(ks @ np.linalg.inv(B))).max() < 1e-9
    bank = np.load("work/" + key + ".npz")
    x = bank["x"]
    weights = bank["rows"][:, :, 0]
    sign = np.repeat([1.0, -1.0], m)
    # Estimate each channel on the same deterministic time subsample.
    skip = max(1, x.shape[1] // samples)
    x = x[:, ::skip]
    weights = weights[:, ::skip]
    results = []
    for sample in x.reshape(-1, n, 2):
        z = np.exp(1j * sample @ ks.T)
        vals = []
        for rho in (z.sum(0), sign @ z):
            h = abs(rho / n) ** 2
            vals.extend([h[:-4].mean(), h[-4], h[-3:].mean()])
        z = np.exp(1j * sample @ k.T)
        Q = (abs(sign @ z) ** 2 / n - 1) @ v
        Qc = (abs(z.sum(0)) ** 2 / n - 1) @ v
        M = ((z * v) @ z.conj().T + (z.conj() * v) @ z.T) / n
        M *= np.outer(sign, sign)
        np.fill_diagonal(M, 0)
        assert abs(M.sum() / 2 - Q) < 1e-10
        D = abs(Q) ** 2 - (abs(M.sum(1)) ** 2).sum() + (abs(M) ** 2).sum() / 2
        vals.extend([Q.real, Q.imag, Qc.real, Qc.imag, abs(Q) ** 2, D])
        # Ordered-center disjoint quadrupole. Keep distance bins separate.
        u = sample[:, None] - sample
        u = u @ np.linalg.inv(s.L)
        dist = np.linalg.norm((u - np.rint(u)) @ s.L, axis=2)
        # Bins end inside half of each cell height.
        a = M.sum(1)
        H = ((a[:, None] - M) * (a[None, :] - M).conj() - M @ M.conj().T).real
        np.fill_diagonal(H, 0)
        assert abs(H.sum() / 4 - D) < 1e-9
        for l, r in [(0.0, 2.5), (2.5, 4.5), (4.5, 6.5)]:
            I = (dist >= l) & (dist < r) & (~np.eye(n, dtype=bool))
            vals.extend([H[I].sum() * n * n / 4, I.sum()])
        # A single fluctuating staggered axis contributes to both quantities.
        # Remove its best linear prediction as a descriptive covariance diagnostic.
        r = vals[4]
        vals.extend([r * r, Q.real * r, Q.imag * r])
        results.append(vals)
    z = np.array(results).reshape(*weights.shape, -1)

    extra = []
    checks = {}

    def jk(w, z):
        a = (w[:, :, None] * z).sum(1)
        u = w.sum(1)
        b = np.vstack([a.sum(0), a.sum(0) - a]) / np.r_[u.sum(), u.sum() - u][:, None]
        Q = b[:, 6] + 1j * b[:, 7]
        Qc = b[:, 8] + 1j * b[:, 9]
        disc = (
            (1 - 4 / n) * abs(Q) ** 2
            + abs(Qc + Q) ** 2 / (4 * m * (m - 1))
            + abs(Qc - Q) ** 2 / (4 * m * m)
        )
        # Radial means are disjoint only. Global connected subtraction has no radial conditioning.
        var = b[:, 10] - abs(Q) ** 2
        axisVar = b[:, 18] - b[:, 4] ** 2
        checks.update(
            essFraction=w.mean() ** 2 / (w * w).mean(),
            maxRelativeWeight=abs(w / w.mean()).max(),
            minLeaveOneMass=((u.sum() - u) / u.sum()).min(),
            minRadialCount=b[:, 13:18:2].min(),
            minAxisVariance=axisVar.min(),
            minQuadrupoleVariance=var.min(),
        )
        explained = abs(b[:, 19] + 1j * b[:, 20] - Q * b[:, 4]) ** 2 / axisVar
        y = np.c_[
            b[:, :6],
            n * var,
            n * (b[:, 11] - disc),
            b[:, 12:18:2] / b[:, 13:18:2],
            explained / var,
            n * (var - explained),
            axisVar / b[:, 4] ** 2,
        ]
        if omit_stripe:
            cov = b[:, 19] + 1j * b[:, 20] - Q * b[:, 4]
            beta = cov / axisVar
            y = np.c_[y, beta.real, beta.imag]
            extra.extend(["betaReal", "betaImag"])
            if slope is not None:
                residual = (
                    var - 2 * (np.conj(slope) * cov).real + abs(slope) ** 2 * axisVar
                )
                y = np.c_[y, n * residual, 1 - residual / var]
                extra.extend(["NfixedResidual", "fixedExplained"])
        return np.c_[y[0], y[1:].std(0) * np.sqrt(len(w) - 1)]

    estimate = jk(weights, z)
    return dict(
        qmin=q.min(),
        qStripe=np.linalg.norm(b[0]) / 2,
        skip=skip,
        measurements=weights.size,
        **(dict(checks=checks) if samples != 40 else {}),
        names="chargeMin chargeStripe chargeBragg spinMin spinStripe spinBragg Nvar NdisjointConnected D0_2.5 D2.5_4.5 D4.5_6.5 explained Nresidual stripeCV2".split()
        + extra,
        estimate=estimate,
        freeNvar=n * (v.conj() @ C @ v).real,
        freeSmin=S[q < q.min() + 1e-8].mean(),
        fockError=err,
    )


def interpolation():
    a = read("competition/data/tiltbase")
    b = read("winding/data/skewbase")

    def mean(d, k):
        return np.array(d[k])[:, 0]

    err = abs(
        sum(mean(a, k) for k in ["linear", "nonlinear", "path"]) - mean(a, "middle")
    )
    r = mean(b, "nonlinear") - sum(
        mean(b, k) for k in ("second", "third", "fourth", "fifth", "sixth")
    )
    assert err.max() < 1e-12 and abs(r).max() < 1e-10
    return dict(decomposition=err, sixthRemainder=r)


if __name__ == "__main__":
    out = {"interpolation": interpolation()}
    for key in sys.argv[1:]:
        out[key] = report(key)
        print(key, out[key], flush=True)
    save("longObservables" if sys.argv[1].startswith("long") else "observables", out)
