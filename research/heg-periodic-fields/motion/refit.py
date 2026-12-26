"""One matched Fourier-only update of D. T and U forces, independent V metric."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import tempfile
import time

import numpy as np
from bounded import integrate, MASS
from crossfit import Values
from densities import Basis
from gram import gram
from joint2 import trial
from plane import data
from uncertainty import _motion


TARGETS = [(64, r) for r in range(30, 34)] + [(128, r) for r in (30, 32, 33)]
COUNTS = dict(T=3584, U=4096, V=3072)
DAY = Path("day/data")
OUT = Path("motion/data")
N_METRIC = 24
SIGMA = .15
RIDGE = .05


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def serialize(x):
    return (json.dumps(x, allow_nan=False, indent=1, default=lambda v: v.tolist()) + "\n").encode()


def exclusive(path, body):
    # Publish only complete bytes. A pre-existing output cannot be replaced.
    with tempfile.NamedTemporaryFile(dir=path.parent) as tmp:
        tmp.write(body)
        tmp.flush()
        os.link(tmp.name, path)


def energy(y):
    w = y[:, :, 0]
    assert w.sum() > 0
    return float((w*y[:, :, 1]).sum()/w.sum())


def weights(w):
    total = w.sum()
    assert total > 0 and (total-w.sum(1)).min() > 0
    return dict(meanSign=total/abs(w).sum(), meanWeight=w.mean(),
                essFraction=w.mean()**2/np.mean(w*w), maxRelative=abs(w).max()/w.mean(),
                minDeleteMass=1-w.sum(1).max()/total)


def inputs(phase, n, rs, registry, streams):
    """Allowlist the three historical stages. Never read X, confirmation or candidate banks."""
    assert phase in ("G", "C") and n in (64, 128) and rs in range(30, 34)
    prefix = f"grid{phase}{n}r{rs}"
    parent = prefix+"D"
    model = data(parent)
    assert (model["n"], model["rs"], model["spin"]) == (
        n, rs, "gasP" if phase == "G" else "polar")
    assert model["basis"] == dict(mesh=n, cut=1.3)
    assert not any(k in model for k in ("pattern", "elastic"))
    sha = digest(DAY/(parent+".json"))
    jobs = {}
    for stage, count in COUNTS.items():
        for t in (0, 1):
            key = f"{prefix}{stage}1{t}"
            m = data(key)
            assert m["name"] == key and m["fit"] == parent and m["valid"]
            assert (m["n"], m["tw"], m["rs"], m["spin"]) == (n, t, rs, model["spin"])
            assert (m["chainCount"], m["count"]) == (12, count)
            assert bool(m.get("mala", False)) == (stage == "V")
            a = registry[key]
            assert (a["seed"], a["fit"], a["modelSHA256"]) == (m["seed"], parent, sha)
            assert max(a["maxError"]) < 1.e-5
            assert Path("work/day", key+".npz").is_file()
            seeds = [m["seed"]]
            if phase == "C":
                seeds += [m["seed"]+5_000_000, m["seed"]+(14_300_000 if stage == "V" else 7_100_000)]
                if stage != "V":
                    assert Path("work/grid", "shift"+key+".npz").is_file()
                    assert Path("grid/data", "shift"+key+".json").is_file()
            assert not streams.intersection(seeds)
            streams.update(seeds)
            jobs[stage, t] = m, seeds
    return parent, model, sha, jobs


def load(job, selected, ids):
    """Return a signed projected bank for C and a direct unit-weight bank for G."""
    m, seeds = job
    k, n = m["name"], m["n"]
    s = trial(m, m["fit"])
    assert s.p.tolist() == m["p"]
    with np.load(Path("work/day", k+".npz"), allow_pickle=False) as f:
        x, y = f["x"], f["rows"]
    assert x.shape == (12, m["count"], n, 2) and y.shape == x.shape[:2] + (8,)
    assert x.dtype == y.dtype == np.float64 and np.isfinite(y).all()
    np.testing.assert_allclose(energy(y), m["E"][0], atol=1.e-7, rtol=0)
    movement = _motion(x, k)
    paths = movement.pop("chainIDs")
    assert len(set(paths)) == len(x) and not ids.intersection(paths)
    ids.update(paths)
    meta = dict(key=k, seeds=seeds, motion=movement, chainDigests=paths,
                daySHA256=digest(DAY/(k+".json")))
    idx = [0, x.shape[1]//2]
    z = s.ev(x[:, idx].reshape(-1, n, 2), 2)
    pin = y[:, idx].reshape(-1, 8)
    t = s.kinetic(z)
    ref = np.c_[t+z[:, 4], t-s.K*np.sum(z[:, 5:]**2, axis=1), z[:, 4]]
    meta["pinnedError"] = np.max(abs(ref-np.c_[pin[:, 4:6], pin[:, 1]-pin[:, 2]]), axis=0)
    assert max(meta["pinnedError"]) < 1.e-5
    if selected:
        assert m["count"] % N_METRIC == 0
        idx = (2*np.arange(N_METRIC)+1)*m["count"]//(2*N_METRIC)
        x, y = np.ascontiguousarray(x[:, idx]), np.ascontiguousarray(y[:, idx])
        meta["times"] = idx
    if m["spin"] == "gasP":
        np.testing.assert_array_equal(m["occupied"], s.site)
        assert np.all(y[:, :, 0] == 1) and np.array_equal(y[:, :, 1], y[:, :, 4])
    else:
        if selected:
            y, meta["endpointChecks"] = integrate(s, x, y, seeds[-1])
        else:
            shift = "shift"+k
            d = json.loads(Path("grid/data", shift+".json").read_text())
            assert d["seed"] == seeds[-1] and d["key"] == k
            with np.load(Path("work/grid", shift+".npz"), allow_pickle=False) as f:
                alt = f["rows"]
            assert alt.shape == y.shape and alt.dtype == y.dtype and np.isfinite(alt).all()
            np.testing.assert_array_equal(alt[:, :, 4:], y[:, :, 4:])
            np.testing.assert_allclose(energy(alt), d["new"]["value"][0], atol=1e-7, rtol=0)
            y = alt
        assert abs(y[:, :, 0]).max() <= 1/(1-MASS)+1.e-9
    meta.update(weights(y[:, :, 0]), energy=energy(y), rowsSHA256=hashlib.sha256(
        np.ascontiguousarray(y).data).hexdigest())
    return x, y, meta


def metric(job, values, K, ids):
    x, y, meta = load(job, True, ids)
    w = y[:, :, 0].ravel()
    x = x.reshape(-1, values.b.n, 2)
    O = values(x)
    G = np.zeros((O.shape[1],)*2)
    scale = np.zeros(O.shape[1])
    err = 0.
    for j in range(0, len(x), 32):
        z = values.b.ev(x[j:j+32])
        err = max(err, np.max(abs(z[:, :, 0]-O[j:j+len(z)])))
        block = w[j:j+len(z)]
        for sign in (1., -1.):
            keep = sign*block > 0
            if keep.any():
                g = z[keep, :, 2:] * np.sqrt(abs(block[keep]))[:, None, None]
                part = gram(g)
                G += sign * part
                scale += part.diagonal()
    assert err < 1.e-9
    meta["featureMaxError"] = err
    return K*G/w.sum(), K*scale/abs(w).sum(), O, w, meta


def forces(job, values, center, ids):
    # Per-chain sums give the full force and exact leave-one-chain-out ratios.
    x, y, meta = load(job, False, ids)
    w = y[:, :, 0]
    v = w * (y[:, :, 1] - meta["energy"])
    sums = []
    for chain, a, b in zip(x, w, v):
        f = values(chain) - center
        sums.append(np.stack((a, b)) @ f)
    def deletes(a):
        return np.concatenate((a.sum(0, keepdims=True), a.sum(0, keepdims=True)-a))
    f = deletes(np.stack(sums))
    d = deletes(w.sum(1))[:, None]
    e = deletes(v.sum(1))[:, None]
    force = f[:, 1]/d - (f[:, 0]/d)*(e/d)
    assert np.isfinite(force).all()
    return force, meta


def fit(phase, n, rs, setup, ids):
    started = time.monotonic()
    parent, model, sha, jobs = setup
    K = 5.e5 / (n*rs**2)
    basis = Basis(n, **model["basis"])
    assert basis.names == model["names"] and len(model["w"]) == len(basis.names)
    values = Values(basis)
    met = [metric(jobs["V", t], values, K, ids) for t in range(2)]
    G = np.mean([a[0] for a in met], axis=0)
    np.testing.assert_allclose(G, G.T, rtol=1.e-10, atol=1.e-10)
    G = (G+G.T)*.5
    # Only the diagonal preconditioner uses absolute weights. The force and
    # physical kinetic metric remain signed, even if the latter is indefinite.
    diag = np.sqrt(np.mean([a[1] for a in met], axis=0))
    assert np.isfinite(diag).all() and diag.min() > 0
    A = G/np.outer(diag, diag)
    low = float(np.linalg.eigvalsh(A)[0])
    ridge = RIDGE + max(-low, 0.)
    H = A + ridge*np.eye(len(A))
    blocks = [a[-1] for a in met]
    F = {}
    for stage in "TU":
        for t in range(2):
            center = met[t][2].mean(0)
            f, meta = forces(jobs[stage, t], values, center, ids)
            F[stage, t] = f
            blocks.append(meta)
        print(parent, "force", stage, "seconds", round(time.monotonic()-started, 1), flush=True)

    means = np.stack([.5*(F[j, 0][0]+F[j, 1][0]) for j in "TU"])
    steps = -np.linalg.solve(H, (means/diag).T).T/diag
    scores = -means @ steps.T
    np.testing.assert_allclose(scores, scores.T, rtol=1.e-10, atol=1.e-10)
    assert np.all(np.diag(scores) >= -1.e-10)
    off = (scores[0, 1]+scores[1, 0])/2
    direction = steps.mean(0)
    cost = float(direction @ G @ direction)
    # Every deletion here conditions on the independent metric and the
    # other three force banks. This is a noise check, not a gain SE.
    off_var = 0.
    for stage, t in F:
        opposite = steps[1 if stage == "T" else 0]
        deletion = off - .5*(F[stage, t][1:]-F[stage, t][0]) @ opposite
        off_var += (len(deletion)-1)*deletion.var()
    spreads = []
    for _, _, O, w, _ in met:
        amp = O @ direction
        mass = abs(w)/abs(w).sum()
        spreads.append(dict(pinned=amp.std(), absolute=np.sqrt(mass @ (amp-mass@amp)**2)))
    sd = max(max(z.values()) for z in spreads)
    alpha = min(1., off/cost, SIGMA/max(sd, 1.e-15)) if cost > 0 and off > 0 else 0.
    reason = ("nonpositiveCurvature" if cost <= 0 else
              "nonpositiveCrossScore" if off <= 0 else "updated")
    step = alpha*direction
    delta = 2*alpha*off - alpha**2*cost
    attrs = ("params", "n", "rs", "basis", "names", "spin", "ceiling", "inverseWidth")
    result = {k: model[k] for k in attrs if k in model}
    result.update(w=(np.asarray(model["w"])+step).tolist(), parent=parent,
                  train=[b["key"] for b in blocks])
    assert np.isfinite(result["w"]).all() and alpha*sd <= SIGMA+1.e-12
    np.testing.assert_allclose(np.subtract(result["w"], model["w"]), step, atol=1e-12)
    if not alpha:
        assert result["w"] == model["w"]
    diagnostics = dict(
        parent=parent, parentSHA256=sha, n=n, rs=rs, phase=phase, K=K,
        forceStages=["T", "U"], metricStage="V", featureCount=len(diag),
        metricPerChain=N_METRIC, forcePerTwist=12*(COUNTS["T"]+COUNTS["U"]),
        boundedMass=MASS if phase == "C" else None, inputs=blocks,
        rawMetricMinDiagonal=G.diagonal().min(), normalizedMetricMinEigen=low,
        ridge=ridge, trustLimit=SIGMA, spread=spreads,
        scores=scores, apparent=scores.mean(), corrected=off,
        correctedDeleteChainSEConditionalMetric=np.sqrt(off_var),
        cost=cost, alpha=alpha, decision=reason, predictedGain=delta,
        seconds=time.monotonic()-started, peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        codeSHA256={p: digest(Path(p)) for p in (
            "motion/refit.py", "guide31/crossfit.py", "guide31/values.cpp",
            "day/densities.py", "grid/bounded.py")},
    )
    return result, diagnostics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell", nargs=2, type=int, metavar=("N", "RS"), action="append",
                        help="Repeat to select particular cells. Default excludes 128/31.")
    parser.add_argument("--phase", choices=["G", "C"], help="Default fits both phases")
    args = parser.parse_args()
    cells = [tuple(c) for c in args.cell] if args.cell else TARGETS
    if len(cells) != len(set(cells)) or any(c not in TARGETS+[(128, 31)] for c in cells):
        parser.error("Choose distinct cells at N=64 or 128, rs=30 to 33")
    registry = json.loads(Path("grid/data/integrity.json").read_text())
    OUT.mkdir(exist_ok=True, parents=True)
    tasks = []
    streams, ids = set(), set()
    for n, rs in cells:
        for phase in (args.phase or "GC"):
            tag = f"mx{phase}{n}r{rs}Refit"
            model_path, log_path = [d/(tag+".json") for d in (DAY, OUT)]
            if model_path.exists() or log_path.exists():
                raise FileExistsError(f"{tag} already has output. Select only missing fits.")
            setup = inputs(phase, n, rs, registry, streams)
            tasks.append((phase, n, rs, setup, tag, model_path, log_path))
    for phase, n, rs, setup, tag, model_path, log_path in tasks:
        model, report = fit(phase, n, rs, setup, ids)
        body = serialize(model)
        report.update(name=tag, modelSHA256=hashlib.sha256(body).hexdigest())
        diagnostic = serialize(report)
        exclusive(model_path, body)
        exclusive(log_path, diagnostic)
        print(tag, report["decision"], "alpha", report["alpha"], "predicted",
              report["predictedGain"], "seconds", report["seconds"], flush=True)


if __name__ == "__main__":
    main()
