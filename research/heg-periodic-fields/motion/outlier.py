"""Replay an extreme projected-crystal row without changing any bank or estimator."""
import argparse
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import resource
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
import numpy as np

from plane import Plane, data


OUT = Path("motion/data")
DEFAULT = "mxC64r30R111"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def random_shift(s, d, idx, bounded):
    # Preserve Philox call order and *all* array lengths, including the masked draw.
    size = d["chainCount"] * d["count"]
    j = int(np.ravel_multi_index(idx, (d["chainCount"], d["count"])))
    seed = d["seed"] + (7100000 if bounded else 5000000)
    rng = np.random.Generator(np.random.Philox(seed))
    sigma = np.sqrt(2 / (s.n * s.p[0]))
    if bounded:
        anchor = rng.choice([0,-1,1], size=size, p=[.65,.175,.175])
        uniform = anchor != 0
    f = rng.normal(size=(size, 2)) * sigma @ np.linalg.inv(s.cell)
    f -= np.rint(f)
    if not bounded:
        uniform = rng.random(size) < .03
    f[uniform] = rng.uniform(-.5, .5, (uniform.sum(), 2))
    if not bounded:
        anchor = rng.choice([-1,0,1], size=size, p=[.04,.92,.04])
    h = (f @ s.cell)[j]
    images = np.array(list(product(range(-3,4), repeat=2))) @ s.cell
    distance2 = ((h + images)**2).sum(1)
    Z = 2*np.pi*sigma**2/np.linalg.det(s.cell)
    g = np.exp(-.5*distance2/sigma**2).sum()/Z
    return dict(seed=seed, flat=j, uniform=bool(uniform[j]), anchor=int(anchor[j]),
                h=h, fractional=f[j], sigma=sigma, nearestSigma=np.sqrt(distance2.min())/sigma,
                Z=Z, gaussianVsUniform=g)


def replay(s, d, idx, x, row, bounded=False):
    rnd = random_shift(s, d, idx, bounded)
    a, h, g, Z = (rnd[k] for k in ("anchor","h","gaussianVsUniform","Z"))
    pos = x + (np.arange(-1,2)-a)[:,None,None] * (h/2)
    v = s.ev(pos, 2)
    assert np.isfinite(v).all() and (abs(v[:,1])==1).all()
    logs = v[:,0]
    # Compare both *normalized* joint densities at these same three points.
    amp = v[:,1] * np.exp(logs - logs.max())
    prod = amp[0]*amp[2]
    sides = amp[0]**2 + amp[2]**2
    anchorMass = np.array([.04,.92,.04]) * amp**2
    shiftDensity = .97*g + .03
    dc = shiftDensity * anchorMass.sum()
    joint = np.array([.175,.65*g,.175]) * amp**2
    db = joint.sum()
    wc, wb = prod/dc, prod/db
    conventional = wc/Z
    # Fraction of the rigorous bound on |w|, factored into three [0,1] terms.
    factor = dict(uniformPosterior=.03/shiftDensity,
                  endpointPosterior=.04*sides/anchorMass.sum(),
                  endpointOverlap=2*abs(prod)/sides)
    fraction = float(np.prod(list(factor.values())))
    cap = 1/(.03*.08*Z)
    np.testing.assert_allclose(fraction, abs(conventional)/cap, atol=1.e-13, rtol=1.e-11)
    assert fraction <= 1+1.e-11 and abs(wb) <= 1/.35+1.e-10
    kin = s.kinetic(v)
    t = (kin[0]+kin[2])/2
    V = v[a+1,4]
    cross = s.K * (v[0,5:]@v[2,5:])
    target = np.array([wb if bounded else conventional, t+V, t, t-cross,
                       kin[a+1]+V, kin[a+1]-s.K*(v[a+1,5:]@v[a+1,5:])])
    np.testing.assert_allclose(target[0], row[0], atol=1.e-8, rtol=1.e-10)
    np.testing.assert_allclose(target[1:], row[1:6], atol=1.e-5, rtol=1.e-10)
    np.testing.assert_allclose(v[:,4], V, atol=1.e-5, rtol=0)
    out = dict(random=rnd, signsLMR=v[:,1], logAbsLMR=logs,
               logAbsRelativeToAnchor=logs-logs[a+1], kineticLMR=kin, potential=V,
               crossK=cross, rowStored=row[:6], rowReplayed=target, residual=target-row[:6],
               sameGeometry=dict(shiftVsUniform=shiftDensity,
                   anchorPosterior=anchorMass/anchorMass.sum(),
                   boundedPosterior=joint/db, boundedOverConventionalDensity=db/dc,
                   conventionalNormalizedWeight=wc, conventionalStoredWeight=conventional,
                   boundedWeight=wb, conventionalStoredCap=cap,
                   conventionalCapFraction=fraction, factors=factor))
    if not bounded:
        # A sign change brackets a node along this line. Equal signs do not
        # rule out a pair of crossings. Never use the scan to change a sample.
        u = np.linspace(-1, 1, 33)
        scan = s.ev(x + (u-a)[:,None,None] * (h/2))
        pair = np.flatnonzero(scan[:-1,1]*scan[1:,1] < 0)
        out["line"] = dict(parameters=u, signs=scan[:,1],
                           logAbsRelativeToAnchor=[float(q-logs[a+1]) if np.isfinite(q) else None
                                                   for q in scan[:,0]],
                           signChangeIntervals=np.column_stack([u[pair], u[pair+1]]))
    return out


def audit_oracle(s, d, idx, x, row, replayed):
    import oracle_motion as oracle
    state = oracle.Cross(d)
    np.testing.assert_allclose(s.site, state.site.numpy(), atol=1.e-12, rtol=0)
    pin = oracle.point(state, s, x)
    projected, errors = oracle.projection(state, s, d, idx, x, row, pin, False)
    errors["anchor"] = pin[2]
    r = replayed["random"]
    assert projected["seed"] == r["seed"] and projected["anchor"] == r["anchor"]
    np.testing.assert_allclose(projected["h"], r["h"], atol=1.e-14, rtol=0)
    np.testing.assert_array_equal(projected["signs"], replayed["signsLMR"])
    # Separate the determinant from the common scalar along the sampled shift.
    parts = []
    with oracle.th.no_grad():
        for j in (-1,0,1):
            pos = oracle.tensor(x + (j-r["anchor"])*r["h"]/2)
            y, _ = state.mix(pos)
            A = state.orbitals(y)
            sv = oracle.th.linalg.svdvals(A)
            sign, det = oracle.th.linalg.slogdet(A)
            assert sign.item() == replayed["signsLMR"][j+1]
            parts.append(dict(logAbsDet=det.item(), minSV=sv[-1].item(),
                              maxSV=sv[0].item(), condition=(sv[0]/sv[-1]).item(),
                              envelope=replayed["logAbsLMR"][j+1]-det.item()))
    failed = [f"{label}.{name}" for label, values in errors.items()
              for name, value in values.items() if not value <= oracle.LIMIT[name]]
    return dict(projected=projected, orbitalsLMR=parts, errors=errors, failed=failed,
                limits=oracle.LIMIT, torch=str(oracle.th.__version__),
                sourceSHA256=sha(Path(oracle.__file__)), baseSHA256=sha(Path(oracle.ref.__file__)))


def sensitivity(rows, idx):
    w = rows[...,0]
    obs = rows[...,1:4]
    den = w.sum()
    assert den > 0 and den > w[idx]
    share = w[idx]/den
    means = (w[...,None]*obs).sum((0,1))/den
    # Omit one observation in this job, holding all other jobs' shares fixed.
    contribution = share*obs[idx]
    centered = share*(obs[idx]-means)
    change = -centered/(1-share)
    result = {}
    for j, metric in enumerate(("energy","kinetic","balance")):
        result[metric] = dict(full=means[j], numeratorOverTotalMass=contribution[j],
                              centeredContribution=centered[j], omitOneMinusFull=change[j],
                              omitOneDiagnostic=means[j]+change[j])
    e = w*(obs[...,0]-means[0])
    return dict(share=share, relativeWeight=w[idx]/w.mean(),
                weightESS=w.mean()**2/(w*w).mean(), negative=(w<0).mean(),
                squaredWeightShare=w[idx]**2/(w*w).sum(),
                squaredEnergyInfluenceShare=e[idx]**2/(e*e).sum(),
                maxRelative=abs(w/w.mean()).max(), **result)


def gap_effect(k, d, delta):
    # Only the ordinary crystal job changes in this sensitivity calculation.
    path = OUT / f"gap{d['n']}r{d['rs']}R0R1.json"
    if not path.is_file():
        return None
    g = json.loads(path.read_text())
    if k not in g["jobs"]:
        return None
    assert len(g["jobs"]) == len(set(g["jobs"])) == 8
    stage = k[-4:-2]
    out = {}
    for name, group, coeff in (("batch", g["batches"][stage], .5),
                               ("twist", g["twists"][k[-2:]], .5),
                               ("all", g["all"], .25)):
        observed = group["E"]["gap"]["value"]
        shifted = group["bounded"]["gap"]["value"]
        out[name] = dict(ordinary=observed, bounded=shifted,
                         crystalCoefficient=-coeff, omitOneMinusFull=-coeff*delta,
                         omitOneDiagnostic=observed[0]-coeff*delta)
    return out


def run(key, ad):
    start = time.monotonic()
    d = data(key)
    assert d["valid"] and d["name"] == key and d["spin"] == "polar"
    model = sha(Path("day/data", d["fit"]+".json"))
    meta = OUT/(key+".json")
    if meta.exists():
        rec = json.loads(meta.read_text())
        assert rec["status"] == "complete" and rec["cfg"]["sha"] == model
        for label, value in rec["cfg"].items():
            if label != "sha":
                assert d["chainCount" if label == "chains" else label] == value
    s = Plane(d["n"], d["tw"], "polar", d["fit"], True, d["rs"])
    assert not s.domain and s.elastic is None and s.p[101] == d["tw"]
    np.testing.assert_array_equal(s.p, d["p"])
    with np.load(Path("work/day", key+".npz"), allow_pickle=False) as f:
        x, y = f["x"], f["rows"]
    shape = d["chainCount"], d["count"]
    assert x.shape == (*shape, d["n"], 2) and y.shape == (*shape, 8)
    assert x.dtype == y.dtype == np.float64 and np.isfinite(y).all()
    w, e = y[...,0], y[...,1]
    mean = np.sum(w*e)/w.sum()
    np.testing.assert_allclose(mean, d["E"][0], atol=1.e-7, rtol=0)
    np.testing.assert_allclose(w.mean()**2/(w*w).mean(), d["weightESS"], atol=1.e-12)
    largest = np.unravel_index(np.argmax(abs(w)), shape)
    influential = np.unravel_index(np.argmax(abs(w*(e-mean))), shape)
    bounded = None
    path = Path("work/grid", "shift"+key+".npz")
    if path.exists():
        with np.load(path, allow_pickle=False) as f:
            bounded = f["rows"]
        assert bounded.shape == y.shape and bounded.dtype == y.dtype
        np.testing.assert_array_equal(bounded[...,4:], y[...,4:])
    cases = []
    for idx in dict.fromkeys([largest, influential]):
        row = y[idx]
        record = dict(index=idx, coordinateSHA256=hashlib.sha256(x[idx].tobytes()).hexdigest(),
                      ordinary=replay(s,d,idx,x[idx],row), sensitivity=sensitivity(y,idx))
        if ad:
            record["oracle"] = audit_oracle(s,d,idx,x[idx],row,record["ordinary"])
        if bounded is not None:
            record.update(actualBounded=replay(s,d,idx,x[idx],bounded[idx],True),
                          boundedSensitivity=sensitivity(bounded,idx))
        delta = record["sensitivity"]["energy"]["omitOneMinusFull"]
        record["gapSensitivity"] = gap_effect(key,d,delta)
        cases.append(record)
    return dict(key=key, seed=d["seed"], n=d["n"], rs=d["rs"], twist="1"+str(d["tw"]),
                model=d["fit"], modelSHA256=model, evidence="research only",
                largestAbsWeight=largest, largestAbsEnergyInfluence=influential, cases=cases,
                rawEnergy=d["E"], seconds=time.monotonic()-start,
                peakKiB=resource.getrusage(0).ru_maxrss,
                passed=all(not c["oracle"]["failed"] for c in cases) if ad else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", nargs="?", default=DEFAULT)
    parser.add_argument("--no-oracle", action="store_true")
    args = parser.parse_args()
    if not args.no_oracle:
        import torch
        torch.set_num_threads(1)
        torch.set_num_interop_threads(1)
    result = run(args.key, not args.no_oracle)
    path = OUT / ("outlier_" + ("native_" if args.no_oracle else "") + args.key + ".json")
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, allow_nan=False, indent=1, default=lambda z:z.tolist())+"\n")
    tmp.replace(path)
    for row in result["cases"]:
        print(path, row["index"], row["ordinary"]["sameGeometry"]["factors"],
              row["sensitivity"]["energy"], row["gapSensitivity"], "oracle", result["passed"])
    if result["passed"] is False:
        raise SystemExit("Oracle threshold failed. Inspect the retained diagnostic.")
