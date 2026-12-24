"""Pinned pair and charge Stein controls for direct, disjoint HEG grid banks."""
import json
from pathlib import Path
import resource
import time

import numpy as np

if __package__:
    from . import uncertainty as unc
else:
    import uncertainty as unc


RADII = (1.5, 2.2, 3.3)
NAMES = ("R1.5", "R2.2", "R3.3", "firstStar")
STATS = ("E", "rawE", "correction", *NAMES)
BLOCK, RIDGE = 64, 0.02


def fields(x, g, L, unit, K):
    """Return four unweighted control values per configuration, x,g shape (B,N,2)."""
    b, n, dim = x.shape
    unc._require(dim == 2 and g.shape == x.shape, "Bad argument shapes")
    inv = np.linalg.inv(L)
    unc._require(max(RADII) * np.linalg.norm(inv, axis=0).max() < 0.5,
                 "Pair supports overlap the cell boundary")
    i, j = np.triu_indices(n, 1)
    frac = x @ inv
    diff = frac[:, i] - frac[:, j]
    diff -= np.rint(diff)
    d = diff @ L
    r2 = np.einsum("bpa,bpa->bp", d, d)
    row, pair = np.nonzero(r2 < max(RADII)**2)
    dot = np.einsum("pa,pa->p", d[row, pair], g[row, i[pair]] - g[row, j[pair]])
    r2 = r2[row, pair]
    ans = np.empty((b, len(NAMES)))
    for k, radius in enumerate(RADII):
        y = r2 / radius**2
        u = np.maximum(1 - y, 0.)
        # div F + 2 g.F with F_i=d u^3 and F_j=-F_i.
        v = u*u * ((4 + 2*dot)*u - 12*y)
        ans[:, k] = np.bincount(row, weights=v, minlength=b)

    basis = 2*np.pi*np.linalg.inv(unit.T)
    q = np.vstack([basis, basis.sum(0)])
    modes = L @ q.T / (2*np.pi)
    unc._require(np.allclose(modes, np.rint(modes), atol=1e-10, rtol=0),
                 "Charge star is not periodic on this cell")
    phase = np.exp(1j * (x @ q.T))
    rho = phase.sum(1)
    # F = grad sum_{q in half star} (|rho_q|^2 - N)/N.
    lap = -2 * ((abs(rho)**2 - n) @ (q*q).sum(1))
    cross = -4 * ((g @ q.T) * (phase * rho[:, None].conj()).imag).sum((1, 2))
    ans[:, -1] = (lap + cross) / n
    return K * ans


def _extract(job):
    """One gradient per saved point. Recover K|g|^2 from the pinned balance as a check."""
    from joint2 import trial
    from plane import data

    key = job["key"]
    d = data(key)
    s = trial(d, d["fit"])
    s.original = d.get("original", False)
    np.testing.assert_array_equal(s.p, d["p"])
    if "occupied" in d:
        np.testing.assert_array_equal(s.site, d["occupied"])
    with np.load(Path("work/day", key + ".npz"), allow_pickle=False) as a:
        x = a["x"].reshape(-1, s.n, 2)
        rows = a["rows"]
    m, t = rows.shape[:2]
    y = rows.reshape(m*t, -1)
    # Per-draw sufficient statistics for E, pinned controls and their covariance.
    h = np.empty((m*t, 3 + len(NAMES)))
    h[:, 0] = y[:, 0] * y[:, 1]
    h[:, 1] = y[:, 0]
    h[:, 2] = 1.
    norm_err = 0.
    for first in range(0, len(x), 128):
        sl = slice(first, first + 128)
        v = s.ev(x[sl], 0)
        unc._require(np.isfinite(v).all() and (v[:, 1] != 0).all(), key + " invalid score")
        g = v[:, 5:].reshape(x[sl].shape)
        ref = y[sl, 4] - (y[sl, 1] - y[sl, 2]) - y[sl, 5]
        calc = s.K * (g*g).sum((1, 2))
        err = abs(calc - ref) / (1 + abs(ref))
        unc._require(np.max(err) < 1e-7, key + " score norm disagrees with bank")
        norm_err = max(norm_err, float(np.max(err)))
        h[sl, 3:] = fields(x[sl], g, s.L, s.unit, s.K)
    unc._require(np.isfinite(h).all(), key + " nonfinite control")
    job["scoreNormMaxScaledError"] = norm_err
    return h.reshape(m, t, -1)


def _val(h, beta):
    raw = unc._ratio(h[..., 0], h[..., 1])
    c = h[..., 3:] / h[..., 2, None]
    shift = c @ beta
    return np.concatenate([np.stack([raw - shift, raw, shift], axis=-1), c], axis=-1)


def _stats(banks, beta):
    by_chain = [h.sum(1) for h in banks]
    total = sum(j.sum(0) for j in by_chain)
    value = _val(total, beta)
    covariance = np.zeros((len(value), len(value)))
    for j in by_chain:
        m = len(j)
        deleted = total + (j.sum(0) - m*j) / (m - 1)
        v = _val(deleted, beta)
        v -= v.mean(axis=0)
        covariance += (m - 1)/m * (v.T @ v)
    estimates = np.stack([value, np.sqrt(covariance.diagonal())], axis=1)
    return dict(zip(STATS, estimates.tolist())), covariance, total


def _influence(h, total, beta):
    raw = (h[..., 0] - h[..., 1]*(total[0]/total[1])) * (total[2]/total[1])
    z = h[..., 3:] - total[3:]/total[2]
    c = z @ beta
    return np.concatenate([np.stack([raw - c, raw, c], axis=-1), z], axis=-1)


def _pilot_cov(h):
    """Block covariance of the raw ratio influence and pinned controls, one twist."""
    m, t, _ = h.shape
    unc._require(t >= BLOCK and t % BLOCK == 0, "Pilot needs complete 64-save blocks")
    total = h.sum(axis=(0, 1))
    z = _influence(h, total, np.zeros(len(NAMES)))[..., [1, 3, 4, 5, 6]]
    blocks = z.reshape(m * (t // BLOCK), BLOCK, -1).mean(1)
    return np.cov(blocks, rowvar=False, ddof=1)


def train(keys):
    """Fit one family on the two disjoint N=64 stage A pilot twists."""
    start = time.monotonic()
    keys = list(keys)
    unc._require(len(keys) == 2, "Need one pilot per twist")
    groups = sorted((unc.summary([k]) for k in keys), key=lambda s: s["tw"])
    a, b = groups
    phase = {"gasP": "G", "polar": "C"}[a["spin"]]
    name = f"grid{phase}64r{a['rs']}A"
    unc._require(a["tw"] == 0 and b["tw"] == 1 and a["rs"] == b["rs"]
                 and a["spin"] == b["spin"]
                 and all(s["n"] == 64 and s["fit"] == name for s in groups),
                 "Expected matched 64 A pilots at final twists 10 and 11")
    jobs = [s["jobs"][0] for s in groups]
    unc._check_disjoint(jobs)
    matrices = [_pilot_cov(_extract(j)) for j in jobs]
    cov = np.mean(matrices, axis=0)
    cc = cov[1:, 1:]
    unc._require(np.all(np.diag(cov) > 0), "Degenerate calibration covariance")
    beta = np.linalg.solve(cc + RIDGE*np.diag(np.diag(cc)), cov[1:, 0])
    v = np.r_[1., -beta]
    result = dict(spin=a["spin"], fit=name, rs=a["rs"], n=64, names=list(NAMES),
                  beta=beta.tolist(), block=BLOCK, ridge=RIDGE, pilotCov=cov.tolist(),
                  training=[j["key"] for j in jobs],
                  calibration=[dict(key=j["key"], streams=j["streams"],
                                    motion=dict(chainIDs=j["motion"]["chainIDs"]),
                                    scoreNormMaxScaledError=j["scoreNormMaxScaledError"])
                               for j in jobs],
                  warnings=[s["warnings"] for s in groups],
                  pilotBlockSDRatio=[float(np.sqrt((v @ c @ v)/c[0, 0])) for c in matrices],
                  seconds=time.monotonic()-start, peakKiB=resource.getrusage(0).ru_maxrss)
    json.dumps(result, allow_nan=False)
    return result


def score(keys, params):
    """Evaluate a frozen control on one state. Compatible with uncertainty.contrast."""
    start = time.monotonic()
    raw = unc.summary(keys)
    jobs = raw["jobs"]
    unc._require(raw["spin"] == params["spin"] and params["names"] == list(NAMES),
                 "Control family or basis mismatch")
    unc._check_disjoint(params["calibration"] + jobs)
    beta = np.asarray(params["beta"], dtype=np.float64)
    unc._require(beta.shape == (len(NAMES),) and np.isfinite(beta).all(), "Invalid beta")
    banks = [_extract(j) for j in jobs]
    estimates, cov, total = _stats(banks, beta)
    np.testing.assert_allclose(estimates["rawE"], raw["E"], rtol=1e-10, atol=2e-7)
    results = {k: raw[k] for k in (*unc._STATE, "keys", "jobs", "draws", "chainCount",
                                   "ESS", "neg", "wTail", "meanSign", "pinVariance",
                                   "kinetic", "balance", "pinBalance", "bound", "valid")}
    results.update(estimates)
    results.update(fields=list(STATS), calibration=params["training"], beta=beta.tolist(),
                   chainCovariance=cov.tolist(),
                   warnings=["raw/" + w for w in raw["warnings"]],
                   rawEBlockSE=raw["EBlockSE"], rawELagSE=raw["ELagSE"],
                   rawInfluenceTail=raw["influenceTail"])
    draws = raw["draws"]
    blocks = {k: np.zeros(len(STATS)) for k in raw["EBlocks"]}
    within, square, long_var = np.zeros((3, len(STATS)))
    splits = {k: np.zeros((2, len(STATS))) for k in ("time", "starts")}
    tails = []
    for job, h in zip(jobs, banks):
        m, t = h.shape[:2]
        own, _, _ = _stats([h], beta)
        job.update(own)
        job["rawChains"] = job["chains"]
        job["chains"] = (np.asarray(job["rawChains"]) - h[:, :, 3:].mean(1) @ beta).tolist()
        z = _influence(h, total, beta)
        tails.append(z[:, :, :3].reshape(-1, 3))
        square += (z*z).sum((0, 1))
        within += z.var((0, 1)) * (m*t)
        lrv, job["autocorrelation"] = unc._autocov(z)
        if any(job["autocorrelation"]["atLimit"]):
            results["warnings"].append(job["key"] + "/lagLimit")
        long_var += lrv * (m*t)
        for k in blocks:
            blocks[k] += unc._blocks(z, int(k)) * (m*t)
        split = dict(time=z[:, :t//2].mean(1) - z[:, t//2:].mean(1),
                     starts=z[::2].mean(1) - z[1::2].mean(1))
        share = m*t/draws
        for name, diff in split.items():
            splits[name][0] += share * diff.mean(0)
            splits[name][1] += share**2 * diff.var(0, ddof=1) / len(diff)
    for name, (v, var) in splits.items():
        results[name] = dict(zip(STATS, np.stack([v, np.sqrt(var)], axis=1).tolist()))
    if len(jobs) == 2:
        results["repeat"] = {f: unc._difference(jobs[1][f], jobs[0][f]) for f in STATS}
    for f in ("correction", *NAMES):
        v, se = results[f]
        if v and abs(v) >= 3*se:
            results["warnings"].append(f)
    for name in ("starts", "time", "repeat"):
        for f, (v, se) in results.get(name, {}).items():
            if v and abs(v) >= 3*se:
                results["warnings"].append(name + "/" + f)
    tail = np.quantile(abs(np.concatenate(tails)), [.95, .99, .999, 1], axis=0)
    results.update(influenceTail=tail[:, 0].tolist(), correctionTail=tail[:, 2].tolist(),
                   postSeconds=time.monotonic() - start,
                   postPeakKiB=resource.getrusage(0).ru_maxrss)
    results["seconds"] = raw["seconds"] + results["postSeconds"]
    results["peakKiB"] = max(raw["peakKiB"], results["postPeakKiB"])
    diag = results["diagnostics"] = {}
    for i, f in enumerate(STATS):
        tau = max(1., float(long_var[i] / within[i])) if within[i] else 1.
        diag[f] = dict(tau=tau, lagSE=float(np.sqrt(long_var[i])/draws),
                       influenceVariance=float(square[i]/draws), ess=draws/tau,
                       essPerSecond=draws/tau/results["seconds"],
                       blocks={k: float(np.sqrt(v[i])/draws) for k,v in blocks.items()})
    results.update(EBlocks=diag["E"]["blocks"], EBlockSE=max(diag["E"]["blocks"].values()),
                   ELagSE=diag["E"]["lagSE"])
    json.dumps(results, allow_nan=False)
    return results
