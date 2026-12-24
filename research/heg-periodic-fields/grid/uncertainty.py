"""Independent float64 chain analysis. Run from research/heg-periodic-fields."""
import hashlib
import json
from pathlib import Path

import numpy as np


_FIELDS = ("E", "kinetic", "balance", "pinBalance", "bound")
_STATE = ("fit", "tw", "n", "rs", "spin")


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _unique(values, label):
    _require(len(set(values)) == len(values), "Repeated " + label)


def _motion(x, key):
    # Check that a charge mode changes, even if the chain swaps rows or translates.
    spacing = np.sqrt(2 * np.pi / np.sqrt(3))
    q = (2 * np.pi / spacing) * np.array([[1, -1 / np.sqrt(3)], [0, 2 / np.sqrt(3)]])
    counts, holds, ids = [], [], []
    for chain in x:
        _require(np.isfinite(chain).all(), key + " invalid coordinate")
        ids.append(hashlib.blake2b(np.ascontiguousarray(chain), digest_size=16).hexdigest())
        power = abs(np.exp(1j * (chain @ q.T)).mean(axis=1)) ** 2
        changed = (abs(np.diff(power, axis=0)) > 1e-12).any(axis=1)
        counts.append(int(changed.sum()))
        holds.append(int(np.diff(np.r_[-1, np.flatnonzero(changed), len(changed)]).max() - 1))
    _require(min(counts) > 0, key + " immobile charge chain")
    return dict(chainIDs=ids, chargeMoves=counts, longestHolds=holds,
                minFrequency=min(counts) / (x.shape[1] - 1))


def _ratio(a, b):
    _require(np.all(b > 0), "Nonpositive signed normalization")
    return a / b


def _delete(moments, total):
    """Fixed stratum mass after deleting one chain, for each job in turn."""
    a, b = total
    variance = np.zeros_like(a)
    for x, y in moments:
        m = len(x)
        u = a + (x.sum(0) - m * x) / (m - 1)
        v = b + (y.sum(0) - m * y) / (m - 1)
        loo = _ratio(u, v)
        variance += (m - 1) * loo.var(axis=0)
    return np.sqrt(variance)


def _bank(k):
    _require(isinstance(k, str) and Path(k).name == k and bool(k), "Expected bank name")
    meta = json.loads(Path("day/data", k + ".json").read_text())
    m, t, n = (meta[f] for f in ("chainCount", "count", "n"))
    _require(meta["name"] == k and meta["valid"] is True, k + " invalid metadata")
    _require(meta["seconds"] > 0 and meta["peakKiB"] > 0, k + " invalid resource data")
    _require(m >= 4 and m % 2 == 0 and t >= 8 and t % 2 == 0, k + " need even chains/time")
    _require(n in (64, 128) and meta["tw"] in (0, 1) and meta["rs"] > 0, k + " wrong cell")
    spin = meta["spin"]
    up = {"gasP": n, "polar": n, "gasS": n//2, "gasH": 3*n//4, "pure": n//2}[spin]
    p = np.asarray(meta["p"])
    _require(np.isfinite(p).all() and p[101] == meta["tw"] and p[99] == up
             and p[104] == int(up == n), k + " sector and parameters disagree")
    with np.load(Path("work/day", k + ".npz"), allow_pickle=False) as bank:
        x, y, bound = bank["x"], bank["rows"], bank["bound"]
    _require(x.shape == (m, t, n, 2) and y.shape == (m, t, 8)
             and bound.shape == (m, t), k + " bad shape")
    _require(all(a.dtype == np.float64 for a in (x, y, bound)), k + " expected float64")
    _require(np.isfinite(y).all() and np.isfinite(bound).all(), k + " invalid measurement")
    motion = _motion(x, k)
    del x
    w, energy, kinetic, balance, pin, pbal = np.moveaxis(y[:, :, :6], 2, 0)
    _require(np.array_equal((np.diff(pin, axis=1) != 0).sum(1), meta["changes"]),
             k + " motion metadata mismatch")
    if spin.startswith("gas"):
        _require((w == 1).all() and np.array_equal(energy, pin)
                 and np.array_equal(balance, pbal), k + " invalid fluid layout")
    else:
        _require((w != 1).any(), k + " missing translation weights")
    den = np.ones((m, t, len(_FIELDS)))
    den[:, :, :3] = w[:, :, None]
    num = np.stack((energy, kinetic, balance, pbal, bound), axis=2) * den
    moments = num.sum(axis=1), den.sum(axis=1)
    total = tuple(v.sum(0) for v in moments)
    mean = _ratio(*total)
    se = _delete([moments], total)
    job = dict(key=k, seed=meta["seed"], count=t, chainCount=m, motion=motion,
               pinMean=float(pin.mean()), pinVariance=float(pin.var()))
    for field, saved, a, s in zip(_FIELDS, ("E", "T", "balance", "pinBalance", "bound"),
                                  mean, se):
        job[field] = [float(a), float(s)]
        _require(np.allclose(job[field], meta[saved], rtol=2e-10, atol=2e-7),
                 k + " raw data and JSON disagree on " + field)
    _require((moments[1][:, 0] != 0).all(), k + " undefined chain ratio")
    chain_e = moments[0][:, 0] / moments[1][:, 0]
    job["negativeChainNorms"] = int((moments[1][:, 0] < 0).sum())
    _require(np.allclose(chain_e, meta["chains"], rtol=0, atol=2e-7), k + " chain mismatch")
    job["chains"] = chain_e.tolist()
    job["streams"] = [meta["seed"]]
    if not spin.startswith("gas"):
        job["streams"].append(meta["seed"] + 5000000)
    job["ESS"] = float(w.mean()**2 / np.mean(w*w))
    _require(np.isclose(job["ESS"], meta["weightESS"], rtol=1e-10, atol=1e-12),
             k + " signed weight mismatch")
    for f in ("burn", "step", "leaps", "mala", "jitter", "accept", "seconds", "peakKiB"):
        if f in meta:
            job[f] = meta[f]
    return meta, job, num, den, moments


def _autocov(z):
    """Initial monotone sequence applied to pooled within-chain autocovariances."""
    m, t, _ = z.shape
    u = z - z.mean(axis=(0, 1))
    # Zero padding excludes wraparound. Center once per job to retain slow modes.
    nfft = 1 << (2*t - 1).bit_length()
    ft = np.fft.rfft(u, n=nfft, axis=1)
    length = 2 * (t // 4)
    ac = np.fft.irfft(np.mean(abs(ft)**2, axis=0), n=nfft, axis=0)[:length] / t
    pair = np.minimum.accumulate(ac[::2] + ac[1::2], axis=0)
    positive = pair > 0
    variance = np.mean(u*u, axis=(0, 1))
    long_var = np.maximum(variance, 2 * np.maximum(pair, 0).sum(0) - ac[0])
    tau = np.divide(long_var, variance, out=np.ones_like(variance), where=variance > 0)
    diag = dict(tau=tau.tolist(), lagSE=np.sqrt(long_var/(m*t)).tolist(),
                lag1=np.divide(ac[1], ac[0], out=np.zeros_like(variance),
                               where=variance > 0).tolist(),
                lagPairs=positive.sum(0).tolist(), atLimit=positive[-1].tolist())
    return long_var, diag


def _blocks(z, size):
    """Long-run variance of one job from nonoverlapping, nearly equal batches."""
    m, t, _ = z.shape
    edges = np.linspace(0, t, t // size + 1, dtype=int)
    width = np.diff(edges)[None, :, None]
    sums = np.add.reduceat(z, edges[:-1], axis=1)
    residual = sums - width * z.mean(axis=(0, 1))
    return (residual**2 / width).sum(axis=(0, 1)) / (m * (len(edges) - 1) - 1)


def _check_disjoint(jobs):
    _unique([j["key"] for j in jobs], "bank")
    _unique([s for j in jobs for s in j["streams"]], "sampling or translation seed")
    _unique([uid for j in jobs for uid in j["motion"]["chainIDs"]], "coordinate path")


def _difference(a, b):
    return [a[0] - b[0], float(np.hypot(a[1], b[1]))]


def _warnings(stats):
    # Exploratory flags only. Avoid using diagnostics to select or censor samples.
    warnings = []
    for name in ("balance", "bound", "pinBalance"):
        v, s = stats[name]
        if abs(v) >= 3 * s and v != 0:
            warnings.append(name)
    for split in ("time", "starts", "repeat"):
        for name, (v, s) in stats.get(split, {}).items():
            if abs(v) >= 3 * s and v != 0:
                warnings.append(split + "/" + name)
    for j in stats["jobs"]:
        if j["motion"]["minFrequency"] < 0.2:
            warnings.append(j["key"] + "/lowMotion")
        if j["negativeChainNorms"]:
            warnings.append(j["key"] + "/negativeChainNorm")
        if any(j["autocorrelation"]["atLimit"]):
            warnings.append(j["key"] + "/lagLimit")
    return warnings



def summary(keys):
    """Pool disjoint direct day banks for a single fixed state. See uncertainty.md."""
    _require(not isinstance(keys, str), "Pass a list of bank names")
    keys = list(keys)
    _require(bool(keys), "Empty bank list")
    _unique(keys, "bank")
    records = [_bank(k) for k in keys]
    jobs = [r[1] for r in records]
    _check_disjoint(jobs)
    ref = records[0][0]
    for meta, *_ in records[1:]:
        for field in (*_STATE, "p", "occupied"):
            _require(meta.get(field) == ref.get(field), "Mixed states in " + field)
    shortest = min(j["count"] for j in jobs)
    sizes = [2**k for k in range(2, shortest.bit_length() - 1)]
    draws = sum(j["count"] * j["chainCount"] for j in jobs)
    moments = [r[-1] for r in records]
    total = tuple(sum(v.sum(0) for v in parts) for parts in zip(*moments))
    mean = _ratio(*total)
    se = _delete(moments, total)
    result = {k: ref[k] for k in _STATE}
    result.update(keys=keys, jobs=jobs, fields=list(_FIELDS), draws=draws,
                  chainCount=sum(j["chainCount"] for j in jobs),
                  seconds=sum(j["seconds"] for j in jobs),
                  peakKiB=max(j["peakKiB"] for j in jobs))
    result.update({f: [float(a), float(s)] for f, a, s in zip(_FIELDS, mean, se)})

    lag = np.zeros_like(mean)
    blocks = {str(b): np.zeros_like(mean) for b in sizes}
    second = np.zeros_like(mean)
    within = np.zeros_like(mean)
    split = {name: [np.zeros_like(mean), np.zeros_like(mean)] for name in ("starts", "time")}
    w_all, energy_inf = [], []
    for _, job, num, den, _ in records:
        m, t = den.shape[:2]
        z = (num - den * mean) / (total[1] / draws)
        w_all.append(den[:, :, 0].ravel())
        energy_inf.append(z[:, :, 0].ravel())
        second += (z*z).sum(axis=(0, 1))
        within += m * t * np.var(z, axis=(0, 1))
        lrv, job["autocorrelation"] = _autocov(z)
        lag += m * t * lrv
        for b in sizes:
            blocks[str(b)] += m * t * _blocks(z, b)
        starts = z[::2].mean(axis=1) - z[1::2].mean(axis=1)
        time = z[:, :t//2].mean(axis=1) - z[:, t//2:].mean(axis=1)
        share = m*t / draws
        for name, values in (("starts", starts), ("time", time)):
            split[name][0] += share * values.mean(axis=0)
            split[name][1] += share**2 * values.var(axis=0, ddof=1) / len(values)
    for name, (v, var) in split.items():
        result[name] = {f: [float(a), float(s)] for f, a, s in zip(_FIELDS, v, np.sqrt(var))}
    if len(jobs) == 2:
        result["repeat"] = {f: _difference(jobs[1][f], jobs[0][f]) for f in _FIELDS}

    weights = np.concatenate(w_all)
    rel = weights / weights.mean()
    pin_mean = sum(j["pinMean"] * j["count"] * j["chainCount"] for j in jobs) / draws
    pin_var = sum((j["pinVariance"] + (j["pinMean"] - pin_mean)**2)
                  * j["count"] * j["chainCount"] for j in jobs) / draws
    result.update(
        ESS=float(1 / np.mean(rel**2)),
        neg=float(np.mean(rel < 0)),
        meanSign=float(weights.sum()/abs(weights).sum()),
        wTail=np.quantile(abs(rel), [.95, .99, .999, 1]).tolist(),
        influenceTail=np.quantile(abs(np.concatenate(energy_inf)), [.95, .99, .999, 1]).tolist(),
        pinVariance=pin_var,
    )
    result["diagnostics"] = {}
    for i, f in enumerate(_FIELDS):
        curve = {b: float(np.sqrt(v[i]) / draws) for b, v in blocks.items()}
        tau = max(1., float(lag[i] / within[i])) if within[i] else 1.
        result["diagnostics"][f] = dict(
            blocks=curve, lagSE=float(np.sqrt(lag[i])/draws),
            influenceVariance=float(second[i]/draws), tau=tau,
            ess=draws/tau, essPerSecond=draws/tau/result["seconds"],
        )
    d = result["diagnostics"]["E"]
    result.update(valid=True, EBlocks=d["blocks"], EBlockSE=max(d["blocks"].values()),
                  ELagSE=d["lagSE"], warnings=_warnings(result))
    json.dumps(result, allow_nan=False)
    return result


def contrast(g10, g11, c10, c11):
    """Matched final twists with conditionally independent samples, gas minus crystal."""
    states = (g10, g11, c10, c11)
    _require([s["tw"] for s in states] == [0, 1, 0, 1], "Expected final twists 10,11,10,11")
    for field in ("n", "rs"):
        _require(len({s[field] for s in states}) == 1, "Different " + field)
    _require([s["spin"] for s in states] == ["gasP", "gasP", "polar", "polar"],
             "Expected polarized gas and polarized crystal")
    _check_disjoint([job for s in states for job in s["jobs"]])

    def combine(arms, signs):
        # These are matched cells with disjoint draws. No common-random-number term.
        def rss(values):
            return float(np.linalg.norm(np.asarray(values) * signs))

        ans = {}
        for f in _FIELDS:
            ans[f] = [float(np.dot(signs, [s[f][0] for s in arms])),
                      rss([s[f][1] for s in arms])]
        common = set.intersection(*(set(s["EBlocks"]) for s in arms))
        ans["EBlocks"] = {b: rss([s["EBlocks"][b] for s in arms])
                          for b in sorted(common, key=int)}
        ans["EBlockSE"] = rss([s["EBlockSE"] for s in arms])
        ans["ELagSE"] = rss([s["ELagSE"] for s in arms])
        return ans

    result = combine(states, [.5, .5, -.5, -.5])
    result.update(n=g10["n"], rs=g10["rs"], sign="gas minus crystal",
                  keys=[s["keys"] for s in states],
                  byTwist={"10": combine((g10, c10), [1, -1]),
                           "11": combine((g11, c11), [1, -1])},
                  twist11Minus10=combine(states, [-1, 1, 1, -1]),
                  gas=combine((g10, g11), [.5, .5]),
                  crystal=combine((c10, c11), [.5, .5]),
                  warnings=[dict(keys=s["keys"], warnings=s["warnings"])
                            for s in states if s["warnings"]])
    json.dumps(result, allow_nan=False)
    return result
