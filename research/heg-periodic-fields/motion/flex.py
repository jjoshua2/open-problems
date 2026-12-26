"""Research-only local pinned solve. Keep the Fourier amplitudes fixed."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import time

import numpy as np

from joint2 import SCALAR, State, envelope, gram, trial
from plane import data, out

NA = len(SCALAR)
GATES = ((39, 19, 32), (72, 42, 65), (98, 89, 95))
SPIN_SLOTS = ((24,29), (32,39), (47,52), (55,62), (65,72))
AMP_H, NODE_H = 2.e-5, 3.e-6


def require(ok, text):
    if not ok:
        raise ValueError(text)


def check_spin(p):
    # The dipole and quadrupole kernels label the two row halves even
    # in a polarized determinant. All coefficients coupling to these
    # fictitious spin fields must vanish before any evaluation.
    require(p.shape == (105,) and p[104] == 1, "Expected polarized parameters")
    for lo, hi in SPIN_SLOTS:
        require(not p[lo:hi].any(), f"Row-dependent spin residual p[{lo}:{hi}]")
    np.testing.assert_array_equal(p[73:81], p[81:89])


def basis(p, spin):
    """Rows map fit coordinates to native parameters. Tie both flow channels."""
    eye = np.eye(len(p))
    ids = SCALAR + ([0] if spin == "polar" else []) + [95, 96, 97]
    rows = list(eye[ids])
    names = [f"p{i}" for i in ids]
    rc = p[100]
    require(0 < rc < 6, "Invalid polynomial range")
    P = np.polynomial.Polynomial
    x = P([0., 1.])
    B = [math.comb(7, j) * x**j * (1-x)**(7-j) for j in range(8)]
    B[0] += (10/7)*B[1]
    t = np.linspace(0, 1, 257)
    for j in [0, *range(2, 8)]:
        row = np.zeros_like(p)
        norm = np.max(abs((1-t)**3 * B[j](t)))
        # Native polynomial is multiplied by (r-rc)^3.
        z = -B[j].coef / (norm * rc**np.arange(3, 11))
        row[73:81] = row[81:89] = z
        rows.append(row)
        names.append(f"B{j}")
    return names, np.asarray(rows)


def derivative(s, x, direction, ref=None, h=AMP_H):
    """Differentiate an envelope, or a signed amplitude ratio to a fixed parent."""
    p = s.p.copy()
    try:
        s.p[:] = p + h*direction
        u = State.ev(s, x)
        s.p[:] = p - h*direction
        v = State.ev(s, x)
    finally:
        s.p[:] = p
    if ref is None:
        return np.column_stack([u[:, 0]-v[:, 0], u[:, 5:]-v[:, 5:]])/(2*h)
    # Crossing the node of a perturbed trial is allowed. At an exact zero
    # its log gradient is undefined, so repeat just those rows at smaller h.
    bad = (u[:, 1] == 0) | (v[:, 1] == 0)
    ok = ~bad
    vals = np.empty((len(x), x.shape[1]*2+1))
    if bad.any():
        require(h > 1.e-8, "Persistent zero in tangent evaluation")
        vals[bad] = derivative(s, x[bad], direction, ref[bad], h/2)

    def ratio(a):
        r = (a[ok, 1] * ref[ok, 1]) * np.exp(a[ok, 0] - ref[ok, 0])
        return r, r[:, None]*(a[ok, 5:] - ref[ok, 5:])

    plus, gp = ratio(u)
    minus, gm = ratio(v)
    vals[ok, 0] = (plus-minus)/(2*h)
    vals[ok, 1:] = (gp-gm)/(2*h)
    return vals


def force(v, energy, factor):
    """Return rows with exact mean and recentered delete-chain covariance."""
    m, t = energy.shape
    require(m >= 2, "Need at least two chains in a force estimate")
    x = v.reshape(m, t, -1)
    x = x - x.mean(axis=(0,1))
    e = (energy - energy.mean())[:, :, None]
    f = np.broadcast_to(factor, energy.shape)[:, :, None]
    by_chain = (x*e*f).mean(1)

    def leave(a):
        u = a.mean(1)
        return (u.sum(0) - u)/(m-1)

    # x and e were centered on the full job. Their means after deleting
    # a chain need not vanish. The spatial window multiplies the product
    # only, so each centering correction uses an unweighted mean.
    lx, le = leave(x), leave(e)
    deleted = (by_chain.sum(0) - by_chain)/(m-1)
    deleted -= lx*leave(e*f) + le*leave(x*f) - lx*le*leave(f)
    return by_chain.mean(0) - (m-1)*(deleted-deleted.mean(0))


def window(y):
    # y = min(1, cN/|grad log Psi|^2). Amplifies up to 81/49 at y=3/7.
    return y * (9 + y*(7*y-15))


def check_differences(s, a, x, e, q, directions, cols):
    """Compare native steps with half steps, before metric regularization."""
    ref = State.ev(s, x)
    check = s.ev(x, 2)
    delta = s.kinetic(check) + check[:, 4] - e
    checks = dict(pinned=float(abs(delta).max()))
    require(checks["pinned"] < 1.e-5, "Stale bank or evaluator")
    np.testing.assert_allclose((check[:,5:]**2).sum(1), q, rtol=1.e-8, atol=1.e-6)
    half = np.empty_like(cols)
    for i, direction in enumerate(directions):
        if i < NA:
            half[:,i] = derivative(a, x, direction, h=AMP_H/2)
        else:
            half[:,i] = derivative(s, x, direction, ref, h=NODE_H/2)
    rng = np.random.default_rng(81126)
    groups = {"low": slice(0,len(x)//2), "high": slice(len(x)//2,None)}
    for label, rows in groups.items():
        checks[label] = dict(qOverN=q[rows]/s.n)
    for name, cut in [("amplitude", slice(None, NA)), ("nodes", slice(NA, None))]:
        z = rng.normal(size=len(directions[cut]))
        z /= np.linalg.norm(z)
        actual = derivative(s, x, z@directions[cut], ref, h=2.e-6)
        estimate = np.einsum("i,bij->bj", z, cols[:,cut,:])
        err = abs(actual-estimate)/(1+abs(actual))
        diff = abs(half[:,cut]-cols[:,cut])/(1+abs(half[:,cut]))
        checks[name] = float(err.max())
        for label, rows in groups.items():
            checks[label][name] = dict(mixed=float(err[rows].max()),
                                        halfStep=float(diff[rows].max()))
            require(max(err[rows].max(),diff[rows].max()) < 3.e-4,
                    f"{label} {name} tangent mismatch {checks[label][name]}")
    return checks


def collect(key, d, model, directions, stride, cutoff):
    tick = time.monotonic()
    check_spin(np.asarray(d["p"]))
    s = trial(d, d["fit"])
    a = envelope(d, d["fit"])
    require(not s.domain and s.elastic is None, "Only polarized grid states")
    np.testing.assert_array_equal(d["p"], s.p)
    np.testing.assert_array_equal(model["w"], s.w)
    np.testing.assert_array_equal(s.p[73:81], s.p[81:89])
    if "occupied" in d:
        np.testing.assert_array_equal(s.site, d["occupied"])
    with np.load(Path("work/day", key + ".npz"), allow_pickle=False) as f:
        X = f["x"]
        Y = f["rows"]
    m, l = d["chainCount"], d["count"]
    require(X.shape == (m,l,s.n,2) and Y.shape == (m,l,8), "Wrong bank shape")
    require(X.dtype == Y.dtype == np.float64, "Require float64 banks")
    require(np.isfinite(Y).all() and np.isfinite(X).all(), "Nonfinite bank")
    require(np.min(d["changes"]) > .2*l, "Check slow or immobile starts")
    require(d["spin"] != "gasP" or (Y[:,:,0] == 1).all(), "Expected direct gas draws")
    require(m >= 4 and (l-1)//stride+1 >= 8, "Insufficient chains or draws")
    np.testing.assert_allclose(Y[:, :, 4].mean(), d["pinned"][0], atol=1.e-6, rtol=0.)
    x = X[:, ::stride].reshape(-1,s.n,2).copy()
    y = Y[:, ::stride].copy()
    del X,Y
    e = y[:, :, 4]
    # V = projected E minus projected T. The value is translation invariant.
    q = (e - (y[:, :, 1] - y[:, :, 2]) - y[:, :, 5])/s.K
    require(q.min() > 0, "Bad pinned score norm")
    taper = np.minimum(1., cutoff*s.n/q)
    v = np.empty((len(x), len(directions)))
    grouped = np.zeros((4, len(directions), len(directions)))
    classes = np.repeat(np.arange(m) % 4, e.shape[1])
    alternative = np.zeros_like(grouped[0])
    raw = np.zeros(len(directions))
    step = 96 if s.n == 128 else 192
    # Score ranks across the whole job, independent of the ordering of chains.
    ranks = np.r_[np.linspace(.05,.20,6), np.linspace(.90,.98,6)]
    ids = np.argsort(q.ravel())[(ranks*(len(x)-1)).astype(int)]
    fdcols = np.empty((len(ids),len(directions),2*s.n+1))
    for start in range(0, len(x), step):
        sl = slice(start, start + step)
        xx = x[sl]
        ref = State.ev(s, xx)
        require((ref[:, 1] != 0).all(), "Zero parent amplitude")
        cols = np.empty((len(xx), len(directions), 2*s.n+1))
        for i, direction in enumerate(directions):
            if i < NA:
                cols[:, i] = derivative(a, xx, direction)
            else:
                cols[:, i] = derivative(s, xx, direction, ref, h=NODE_H)
        take = (ids >= start) & (ids < start+len(xx))
        fdcols[take] = cols[ids[take]-start]
        v[sl] = cols[:, :, 0]
        gradients = cols[:, :, 1:]
        raw += np.einsum("bij,bij->i", gradients, gradients)
        w = taper.ravel()[sl]
        gradients[:, NA:] *= w[:, None, None]
        group = classes[sl]
        for k in np.unique(group):
            grouped[k] += gram(gradients if np.all(group==k) else gradients[group==k])
        # Sensitivity to doubling the cutoff. Reuse every unchanged row.
        mask = w < 1.
        if mask.any():
            h = gradients[mask]
            old = gram(h)
            h[:, NA:] *= np.minimum(2., 1./w[mask])[:, None, None]
            alternative += gram(h) - old
    G = grouped.sum(0)
    require(np.isfinite(G).all() and np.isfinite(v).all(), "Nonfinite derivatives")
    checks = check_differences(s,a,x[ids],e.ravel()[ids],q.ravel()[ids],directions,fdcols)
    print("tangents", key, checks, flush=True)

    def subset(groups, mult=1.):
        chosen = np.isin(np.arange(m)%4,groups)
        xx = v.reshape(m,e.shape[1],-1)[chosen]
        energy = e[chosen]
        bare = force(xx, energy, 1.)
        b = force(xx, energy, window(np.minimum(1.,mult*taper[chosen])))
        b[:, :NA] = bare[:, :NA]
        return dict(b=b, bare=bare, avg=xx.mean((0,1)),
                    G=grouped[list(groups)].sum(0)*(s.K/energy.size))

    full = subset(range(4))
    split = {name: [subset(g) for g in sides] for name,sides in (
        ("balanced", ((0,3),(1,2))), ("starts", ((0,2),(1,3))),
        ("steps", ((0,1),(2,3))))}
    double = subset(range(4), 2.)["b"]
    v -= full["avg"]

    factor = s.K/len(x)
    info = dict(key=key, seed=d["seed"], tw=d["tw"], checks=checks,
                rows=len(x), seconds=time.monotonic()-tick, rawDiag=raw*factor,
                regularizedDiag=G.diagonal()*factor,
                fractionTapered=np.mean(taper < 1), qOverN=np.quantile(q/s.n,[.5,.99,1]),
                fractionAmplified=np.mean((taper > 1/7) & (taper < 1)),
                fractionSuppressed=np.mean(taper < 1/7), maxWindow=window(taper).max())
    print("collected", key, len(x), info["seconds"], flush=True)
    picks = np.unique(np.r_[np.linspace(0,len(x)-1,min(192,len(x)),dtype=int),
                            np.argsort(q.ravel())[-12:]])
    return dict(**full, V=v, probe=x[picks], probeV=v[picks], split=split,
                alt=(G+alternative)*factor, double=double, info=info)


def geometry(avg, mat, directions, p):
    """Center each gate's latent basis, then rescale by kinetic length."""
    R = np.eye(len(avg))
    for offset, lo, hi in GATES:
        k = SCALAR.index(offset)
        sel = [j for j,i in enumerate(SCALAR) if lo <= i < hi]
        if abs(avg[k]) > 1.e-12:
            R[k, sel] = -avg[sel] / avg[k]
    center = R.T @ mat @ R
    # Add a weak physical prior before normalization. Protect nearly constant
    # parameter combinations, including offset modes on nearly saturated gates.
    units = np.maximum(1., abs(p))
    units[[39, 72, 98]] *= .3
    units[0] = .2
    units[95:98] = .1
    # Bernstein columns are unit-peak changes of the radial coefficient.
    T = directions.T / units[:, None]
    T[73:89] = 0
    prior = T.T @ T
    prior[-7:, -7:] += np.eye(7)/.1**2
    physical = .01 * (R.T @ prior @ R)
    scale = np.sqrt(np.maximum(np.diag(center+physical), 1.e-12))
    W = R / scale
    return W, (center+physical)/np.outer(scale,scale)


def invroot(M):
    d, v = np.linalg.eigh((M+M.T)/2)
    require(d[0] > 0, "Nonpositive Schur block")
    return (v / np.sqrt(d)) @ v.T, d


def schur(M, W, ridge):
    """Columns Q whiten the damped kinetic price. First NA span amplitudes."""
    H = M + np.diag([ridge]*NA + [2*ridge]*(len(M)-NA))
    A, B = H[:NA, :NA], H[:NA, NA:]
    f = np.linalg.solve(A, B)
    S = H[NA:, NA:] - B.T @ f
    ar, ad = invroot(A)
    sr, sd = invroot(S)
    z = np.zeros_like(H)
    z[:NA, :NA] = ar
    z[:NA, NA:] = -f @ sr
    z[NA:, NA:] = sr
    np.testing.assert_allclose(z.T @ H @ z, np.eye(len(H)), atol=1.e-7)
    return W @ z, dict(amplitudeEigen=ad, nodeEigen=sd)


def average(jobs, field):
    return np.mean([j[field] for j in jobs], axis=0)


def forces(jobs, field):
    # The rows are mean-preserving pseudovalues. Their sample covariance
    # divided by m equals the full recentered chain jackknife covariance.
    by_job = [j[field] for j in jobs]
    force = np.mean([z.mean(0) for z in by_job],axis=0)
    noise = sum(np.cov(z.T, ddof=1)/len(z) for z in by_job)/len(by_job)**2
    return force, noise


def shrink(Q, b, noise):
    """Two separate isotropic signal scales in whitened coordinates."""
    operators, stats = [], []
    for sl in [slice(0, NA), slice(NA, None)]:
        q = Q[:, sl]
        h = q.T @ b
        U = q.T @ noise @ q
        eye = np.eye(len(h))
        v = np.trace(U)/len(h)
        prior = max(float(h@h)/len(h)-v, .25*v, 1.e-16)
        # Few chains relative to the dimension. Shrink sample covariance
        # toward a spherical target independently in each subspace.
        H = np.linalg.solve((prior+.5*v)*eye + .5*U, prior*eye)
        R = q @ H @ q.T
        operators.append(R)
        stats.append(dict(power=h@h, expectedNoise=np.trace(U), prior=prior,
                          effectiveDimension=np.trace(H), fixedOperatorOptimism=2*np.trace(R@noise)))
    return operators, stats


def solve(jobs, directions, p, ridge, cutoff2=False):
    G = average(jobs, "alt" if cutoff2 else "G")
    b, noise = forces(jobs, "double" if cutoff2 else "b")
    W, H = geometry(average(jobs,"avg"), G, directions, p)
    Q, diag = schur(H, W, ridge)
    (amp, node), stats = shrink(Q, b, noise)
    diag.update(amplitude=stats[0], nodes=stats[1])
    return dict(G=G, b=b, noise=noise, amp=-amp@b, node=-node@b, info=diag)


def radial(delta, rc):
    """Bound changes of the total pair-flow multiplier and its radial Jacobian."""
    r = np.linspace(0., 6., 1201)
    t = r*r
    a = np.polynomial.polynomial.polyval(r, delta[73:81]) * np.minimum(r-rc,0.)**3
    taper = (1-(t/36)**4)**3
    h = np.sqrt(t+.09)
    a += taper * ((delta[95]+t*delta[96])*np.exp(-t) +
                  delta[97]*(3.5/(1+2.5*h))**2/h)
    return np.array([max(abs(a)),max(abs(a+r*np.gradient(a,r)))])


def candidate(step, jobs, p, directions, rate, limit):
    delta = step @ directions
    sd = max(np.std(j["V"]@step) for j in jobs)
    flow = radial(delta, p[100])
    # Preserve the existing pair-flow slope at zero and the spin ties.
    require(abs(delta[74]*p[100]-3*delta[73]) < 1.e-9, "Changed flow slope")
    factor = min(rate, limit/max(sd,1.e-15), .10/max(flow[0],1.e-15),
                 .18/max(flow[1],1.e-15))
    for i in (0,39,72,98):
        unit = .15*p[0] if i == 0 else .25*max(1.,abs(p[i]))
        if delta[i]:
            factor = min(factor,unit/abs(delta[i]))
    return factor, dict(unscaledSD=sd, unscaledFlow=flow, effRate=factor)


def sensitivity(step, jobs, sol, alt):
    G = sol["G"]
    b0, _ = forces(jobs,"bare")

    def prediction(A,b):
        return -2*b@step-step@A@step

    by_job = [-2*j["b"].mean(0)@step-step@j["G"]@step for j in jobs]
    return dict(pred=prediction(G,sol["b"]), predDouble=prediction(alt["G"],alt["b"]),
                predRawForce=prediction(G,b0), predByJob=by_job,
                linearSE=2*np.sqrt(max(0.,step@sol["noise"]@step)),
                sd=max(np.std(j["V"]@step) for j in jobs))


def alignment(a, b, G):
    aa = max(0.,a@G@a)
    bb = max(0.,b@G@b)
    return dict(left=np.sqrt(aa), right=np.sqrt(bb),
                cosine=float(a@G@b/np.sqrt(aa*bb)) if min(aa,bb) > 1.e-16 else None)


def split_check(jobs, directions, p, ridge):
    # No metric, gate centering, or force covariance is reused in the two
    # fits. Use the pooled metric only for the descriptive angle.
    G = average(jobs,"G")

    def compare(group):
        halves = [[j["split"][group][side] for j in jobs] for side in (0,1)]
        fit = [solve(part,directions,p,ridge) for part in halves]
        result = dict(chainsByJob=[[len(j["b"]) for j in part] for part in halves])
        for name in ("amp","node","joint"):
            delta = [s[name] if name != "joint" else s["amp"]+s["node"] for s in fit]
            stats = alignment(*delta,G)
            stats.update(oppositeLinear=[], oppositeSE=[], oppositePrice=[])
            for k, step in enumerate(delta):
                other = fit[1-k]
                stats["oppositeLinear"].append(-2*other["b"]@step)
                stats["oppositeSE"].append(2*np.sqrt(max(0.,step@other["noise"]@step)))
                stats["oppositePrice"].append(step@other["G"]@step)
            result[name] = stats
        return result

    return dict(**compare("balanced"), starts=compare("starts"), steps=compare("steps"))


def probe(d, job, step, delta):
    """Small diagnostic subset of training positions. Never an energy estimate."""
    s = trial(d, d["fit"])
    x = job["probe"]
    before = State.ev(s,x)
    s.p[:] += delta
    after = State.ev(s,x)
    require(np.isfinite(after).all() and (after[:,1]!=0).all(), "Invalid candidate")
    log = after[:,0] - before[:,0]
    w = np.exp(2*(log-log.max()))
    residual = log - job["probeV"]@step
    return dict(draws=len(x), sd=log.std(), ESS=w.mean()**2/np.mean(w*w),
                maxWeight=w.max()/w.mean(), signChanges=np.count_nonzero(after[:,1]!=before[:,1]),
                nonlinearSD=residual.std(), maxCenteredError=max(abs(residual-residual.mean())))


def train(tag, keys, stride=None, rate=.65, limit=.14, amp_tag=None, half_tag=None,
          ridge=.04, cutoff=6.):
    """Write day models for a joint step and optional amplitude-only and half steps."""
    start = time.monotonic()
    keys = list(keys)
    require(keys and len(keys)%2==0 and len(set(keys))==len(keys), "Use pairs of distinct banks")
    meta = list(map(data,keys))
    first = meta[0]
    parent = first["fit"]
    model = data(parent)
    p = np.asarray(model["params"],dtype=float)
    require(model["spin"] in ("gasP","polar") and model["n"] in (64,128),
            "Use direct triangular polarized banks")
    check_spin(p)
    require(len({d["seed"] for d in meta})==len(meta), "Duplicate seeds")
    for j,(k,d) in enumerate(zip(keys,meta)):
        require(d["valid"] and d["name"]==k and d["fit"]==parent
                and d["tw"]==j%2 and all(d[f]==model[f] for f in ("spin","n","rs")),
                "Wrong training bank " + k)
        require(not k.startswith(("mxG128r31X3","mxC128r31X3","mxG128r31X4",
                                  "mxC128r31X4","mxG128r31X5","mxC128r31X5")),
                "X3-X5 reserved by motion/plan.md")
        pp = p.copy()
        pp[101] = d["tw"]
        np.testing.assert_array_equal(pp, d["p"])
    tags = [t for t in (tag,amp_tag,half_tag) if t is not None]
    require(not Path("motion/data",tag+"Flex.json").exists(), "Choose a fresh solve name")
    require(len(set(tags)) == len(tags), "Conflicting candidate names")
    for t in tags:
        require(Path(t).name==t and t and not Path("day/data",t+".json").exists(),
                "Choose a fresh candidate name " + t)
    if stride is None:
        stride = max(1, math.ceil(sum(d["chainCount"]*d["count"] for d in meta)/16500))
    require(stride > 0 and min(rate,limit,ridge,cutoff)>0, "Invalid hyperparameter")
    names, directions = basis(p,model["spin"])
    jobs = [collect(k,d,model,directions,stride,cutoff) for k,d in zip(keys,meta)]
    sol = solve(jobs,directions,p,ridge)
    alt = solve(jobs,directions,p,ridge,True)
    joint = sol["amp"] + sol["node"]
    fac, trust = candidate(joint,jobs,p,directions,rate,limit)
    steps = {tag:("joint",joint*fac,trust)}
    if half_tag:
        steps[half_tag] = ("half",joint*(.5*fac), dict(trust,effRate=.5*fac))
    if amp_tag:
        scale, amp_trust = candidate(sol["amp"],jobs,p,directions,rate,limit)
        steps[amp_tag] = ("amplitude",sol["amp"]*scale,amp_trust)
    sha = hashlib.sha256(Path("day/data",parent+".json").read_bytes()).hexdigest()
    common = dict(parent=parent, parentSHA256=sha, train=keys, stride=stride,
                  rate=rate, limit=limit, ridge=ridge, cutoff=cutoff,
                  trainCount=sum(len(j["V"]) for j in jobs))
    diag = dict(**common, columns=names, banks=[j["info"] for j in jobs],
                force=sol["b"], forceSE=np.sqrt(np.diag(sol["noise"])),
                rawForce=forces(jobs,"bare")[0], largerCutForce=alt["b"],
                solve=sol["info"], split=split_check(jobs,directions,p,ridge),
                cutoffAlignment={name:alignment(sol[name],alt[name],sol["G"])
                                 for name in ("amp","node")}, candidates={})
    payloads = {}
    for label,(kind,step,limits) in steps.items():
        delta = step @ directions
        par = p + delta
        check_spin(par)
        require((model["spin"]=="gasP" and par[0]==0) or
                (model["spin"]=="polar" and par[0]>0), "Invalid orbital width")
        tests = [probe(d,j,step,delta) for d,j in zip(meta,jobs)]
        checks = sensitivity(step,jobs,sol,alt)
        diag["candidates"][label] = dict(**checks, **limits, delta=delta, step=step, probe=tests)
        item = {k:model[k] for k in ("n","rs","basis","names","w","spin",
                                      "ceiling","inverseWidth") if k in model}
        item.update(common,params=par,kind=kind,delta=delta,effRate=limits["effRate"],
                    pred=checks["pred"],sd=checks["sd"])
        payloads[label] = item
    elapsed = time.monotonic()-start
    peak = resource.getrusage(0).ru_maxrss
    diag.update(seconds=elapsed,peakKiB=peak)
    path = Path("motion/data",tag+"Flex.json")
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(diag,default=lambda x:x.tolist(),allow_nan=False,indent=1)+"\n")
    for label,item in payloads.items():
        item.update(seconds=elapsed,peakKiB=peak)
        out(label,item)
        print("training proxy",label,item["pred"],"sd",item["sd"],"rate",item["effRate"],
              "seconds",elapsed,flush=True)
    return payloads[tag]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("tag")
    cli.add_argument("keys",nargs="+")
    cli.add_argument("--stride",type=int)
    cli.add_argument("--amp-tag")
    cli.add_argument("--half-tag")
    for name,value in dict(rate=.65,limit=.14,ridge=.04,cutoff=6.).items():
        cli.add_argument("--"+name,type=float,default=value)
    train(**vars(cli.parse_args()))
