"""Translation-invariant phase locking of the first density triangle and controls."""

import argparse
from itertools import combinations, permutations, product
import json
from pathlib import Path
import resource
import time

import numpy as np
from order import geometry


GROUPS = ("star", "tilted", "inner30", "starMinusTilted")
METRICS = ("power", "triplet", "closure")


def triangles(n):
    L, groups, _, _ = geometry(n)
    B = 2 * np.pi * np.linalg.inv(L.T)
    G = groups["Bragg"][:2]
    g = np.linalg.norm(G[0])

    def exact(v):
        h = np.asarray(v) @ G @ np.linalg.inv(B)
        np.testing.assert_allclose(h, np.rint(h), atol=1e-10, rtol=0)
        return np.rint(h).astype(int)

    # Both tori admit these triangles. The second is turned 30 degrees and
    # shortened by sqrt(3)/2. In the tilted comparison below we match mean q^2.
    star = exact([[1, 0], [0, 1], [-1, -1]])
    inner = exact([[1, 0.5], [-0.5, 0.5], [-0.5, -1]])
    assert 32 * np.linalg.svd(B, compute_uv=False).min() > 1.1 * g
    h = np.array(list(product(range(-31, 32), repeat=2)))
    q = h @ B
    r = np.linalg.norm(q, axis=1) / g
    align = np.cos(6 * np.arctan2(q[:, 1], q[:, 0]))
    # Bragg directions have align=-1. Keep each leg within 10 degrees of
    # a turned axis. Use integer labels through the closure/deduplication step.
    good = (r >= 0.9) & (r <= 1.1) & (align >= 0.5 - 1.e-12)
    modes = set(map(tuple, h[good]))
    tilted = []
    for a, b in product(sorted(modes), repeat=2):
        c = (-a[0] - b[0], -a[1] - b[1])
        if a < b < c and c in modes and a < (-c[0], -c[1]):
            tilted.append((a, b, c))
    tri = np.array([star, inner, *tilted], dtype=int)
    assert not tri.sum(1).any()
    r2 = np.square(tri @ B / g).sum(-1).mean(1)
    np.testing.assert_allclose(r2[:2], [1.0, 0.75], atol=1.e-12)
    low = r2[2:] < 1 - 1.e-12
    high = ~low
    assert low.any() and high.any()
    lo, hi = r2[2:][low].mean(), r2[2:][high].mean()
    fraction = (1 - lo) / (hi - lo)
    W = np.zeros((3, len(tri)))
    W[0, 0] = W[2, 1] = 1
    W[1, 2:] = np.where(low, (1 - fraction) / low.sum(), fraction / high.sum())
    np.testing.assert_allclose(W.sum(1), 1.0, atol=1.e-12)
    np.testing.assert_allclose(W @ r2, [1, 1, 0.75], atol=1.e-12)
    # Evaluate one of each +/- pair and conjugate the other.
    rev = (tri[..., 0] < 0) | ((tri[..., 0] == 0) & (tri[..., 1] < 0))
    uniq, idx = np.unique(np.where(rev[..., None], -tri, tri).reshape(-1, 2),
                          axis=0, return_inverse=True)
    info = dict(tiltedCount=len(tilted), qG=float(g), modes=len(uniq),
                meanQ2overG2=(W @ r2).tolist(), tiltedUpperMass=float(fraction),
                tiltedMeanQ2Sides=[float(lo), float(hi)])
    return (uniq @ B, idx.reshape(tri.shape[:2]), rev, W), info


def moments(x, basis):
    """Per frame and group, return power, distinct triplet, raw product, modulus."""
    n = x.shape[1]
    k, idx, rev, W = basis
    angle = x @ k.T
    rho = (np.cos(angle).sum(1) + 1j * np.sin(angle).sum(1)) / n
    v = rho[:, idx]
    z = np.where(rev, v.conj(), v).prod(-1)
    power = (abs(v)**2).mean(-1) @ W.T
    raw = z.real @ W.T
    distinct = (n*n * raw - 3*n * power + 2) / ((n-1)*(n-2))
    return np.stack([power, distinct, raw, abs(z) @ W.T], -1)


def cycles(occ, tri):
    """Closed triangles of nonzero integer shifts in a polarized Slater sea."""
    filled = set(map(tuple, occ))
    n = len(occ)
    assert len(filled) == n and n >= 3 and not tri.sum(axis=1).any()
    assert np.all(tri.any(axis=-1))

    def count(a, b):
        return sum(tuple(i) in filled and tuple(j) in filled
                   for i, j in zip(occ+a, occ+b))

    def one(a, b, c):
        pairs = sum(count(q, q) for q in (a, b, c))
        triples = count(a, -c) + count(b, -c)
        return [(3*n - pairs)/(3*n*n), triples/(n*(n-1)*(n-2))]

    return np.array([one(*row) for row in tri])


def free(d, basis):
    """Exact finite-cell power and distinct triple for each closed shell."""
    n = d["n"]
    L = geometry(n)[0]
    B = 2*np.pi * np.linalg.inv(L.T)
    h = np.array(list(product(range(-24, 25), repeat=2)))
    twist = np.array([1, d["tw"]]) / 2
    radius = np.linalg.norm((h + twist) @ B, axis=1)
    order = np.argsort(radius)
    assert radius[order[n]] - radius[order[n-1]] > 1.e-8
    occ = h[order[:n]]
    if d["spin"] == "gasP":
        u = np.asarray(d["occupied"])
        labels = np.vstack([u, -u]) @ np.linalg.inv(B) - twist
        np.testing.assert_allclose(labels, np.rint(labels), atol=1e-9, rtol=0)
        assert set(map(tuple, np.rint(labels).astype(int))) == set(map(tuple, occ))
    k, idx, rev, W = basis
    q = k[idx] * np.where(rev, -1, 1)[..., None]
    tri = np.rint(q @ np.linalg.inv(B)).astype(int)
    np.testing.assert_allclose(tri @ B, q, atol=1e-10, rtol=0)
    ref = W @ cycles(occ, tri)
    ref = np.vstack([ref, ref[0] - ref[1]])
    return {f"{k}.{m}": float(ref[i, j]) for i, k in enumerate(GROUPS)
            for j, m in enumerate(METRICS[:2])}


def weighted(w, v):
    # Frame statistics are translation invariant. Weight them at the anchor.
    w = w[..., None, None]
    return np.concatenate([np.broadcast_to(w, v[..., :1].shape), w*v], -1)


def jack(y):
    """Full and leave-one-group-out estimates. Rows are group sums."""
    s = y.sum(0)
    z = np.concatenate([s[None], s - y], axis=0)
    if (z[..., [0, 4]] <= 0).any():
        raise ValueError("Nonpositive norm or amplitude mass in a signed ratio")
    est = np.stack([z[..., 1]/z[..., 0], z[..., 2]/z[..., 0], z[..., 3]/z[..., 4]], -1)
    return np.concatenate([est, est[:, :1] - est[:, 1:2]], axis=1)


def se(a):
    return a[1:].std(axis=0) * np.sqrt(len(a) - 2)


def fields(a):
    return {f"{k}.{m}": a[i, j].tolist()
            for i, k in enumerate(GROUPS) for j, m in enumerate(METRICS)}


def pairs(a):
    return fields(np.stack([a[0], se(a)], axis=-1))


def diagnostics(w, z):
    chains, t = w.shape
    main = jack(z.sum(1))
    warnings = []
    block = {}
    for width in (16, 64, 256, 1024, 2048):
        if 2*width <= t and t % width == 0:
            block[width] = se(jack(z.reshape(-1, width, *z.shape[2:]).sum(1)))
    mass = w.sum(1)
    amp = z[..., 4]
    # Relative weight ESS for each closure denominator as well as the bank norm.
    def ess(u):
        return u.mean((0, 1))**2 / (u**2).mean((0, 1))

    norm_ess, amp_ess = ess(w), ess(amp)
    if min(norm_ess, amp_ess.min()) < 0.1:
        warnings.append("lowWeightFraction")
    if (mass <= 0).any():
        warnings.append("nonpositiveChainMass")
    if (abs(main[0, :3, 2]) > 1).any():
        warnings.append("closureOutsidePhysicalRange")
    splits = {}
    for name, left, right in (("time", z[:, :t//2], z[:, -(t//2):]),
                              ("starts", z[::2], z[1::2])):
        if len(left) != len(right) or len(left) < 3:
            continue
        try:
            diff = jack(left.sum(1)) - jack(right.sum(1))
            splits[name] = pairs(diff)
            for k, (a, e) in splits[name].items():
                if abs(a) > 3 * e:
                    warnings.append(name + "/" + k)
        except ValueError as reason:
            warnings.append(name + "/" + str(reason))
    if not block:
        warnings.append("noDividingBlockSize")
    return dict(
        estimate=pairs(main), splits=splits, blockWidths=list(block),
        maxBlockSE=fields(np.max(list(block.values()), axis=0)) if block else {},
        weightESS=float(norm_ess), closureWeightESS=amp_ess.tolist(),
        negative=float((w < 0).mean()), maxRelativeWeight=float(abs(w/w.mean()).max()),
        minLeaveOneMass=float(1 - mass.max()/mass.sum()), warnings=warnings,
    )


def measure(key, shift=False, draws=None):
    start = time.monotonic()
    d = json.loads(Path("day/data", key+".json").read_text())
    n, t, c = d["n"], d["count"], d["chainCount"]
    assert d["name"] == key and d["valid"] and d["spin"] in ("gasP", "polar")
    assert d["tw"] in (0, 1) and d["tw"] == d["p"][101] and d["p"][104] == 1
    if c < 3 or min(t, t if draws is None else draws) < 2:
        raise ValueError("Need at least three chains and two draws")
    with np.load(Path("work/day", key+".npz"), allow_pickle=False) as f:
        x, rows = f["x"], f["rows"]
    assert x.shape == (c,t,n,2) and rows.shape == (c,t,8)
    assert x.dtype == rows.dtype == np.float64
    if d["spin"] == "gasP":
        assert d["up"] == n and (rows[..., 0] == 1).all()
    elif shift:
        with np.load(Path("work/grid", "shift"+key+".npz"), allow_pickle=False) as f:
            alt = f["rows"]
        assert alt.shape == rows.shape and alt.dtype == np.float64
        np.testing.assert_array_equal(alt[..., 4:], rows[..., 4:])
        assert abs(alt[..., 0]).max() <= 1/.35 + 1e-9
        rows = alt
    if draws is not None and draws < t:
        take = np.linspace(0, t, draws, endpoint=False, dtype=int)
        x, rows = x[:, take], rows[:, take]
    w = rows[..., 0]
    assert np.isfinite(w).all()
    basis, info = triangles(n)
    baseline = free(d, basis)
    flat = x.reshape(-1, n, 2)
    v = np.concatenate([moments(flat[i:i+128], basis) for i in range(0, len(flat), 128)])
    assert np.isfinite(v).all()
    z = weighted(w, v.reshape(*w.shape, 3, 4))
    result = diagnostics(w, z)
    return dict(key=key, n=n, rs=d["rs"], fit=d["fit"], spin=d["spin"],
                seed=d["seed"], twist="1"+str(d["tw"]), chains=c,
                shifted=bool(shift and d["spin"] == "polar"), drawsPerChain=w.shape[1],
                geometry=info, free=baseline, **result, seconds=time.monotonic()-start,
                peakKiB=resource.getrusage(0).ru_maxrss)


def selftest():
    rng = np.random.default_rng(611083)
    # Exact spatial determinant sum over all 3-particle configurations of a
    # 4x4 torus. No tested shift wraps the occupied momentum differences.
    occ = np.array([[0, 0], [0, 1], [1, 0]])
    tri = np.array([[[1, 0], [-1, 1], [0, -1]]])
    sites = np.array(list(product(range(4), repeat=2))) * (2*np.pi/4)
    x = sites[np.array(list(combinations(range(len(sites)), 3)))]
    prob = abs(np.linalg.det(np.exp(1j * (x @ occ.T))/4))**2
    np.testing.assert_allclose(prob.sum(), 1, atol=1.e-12)
    power = (abs(np.exp(1j * (x @ tri[0].T)).mean(1))**2).mean(1)
    perm = np.array(list(permutations(range(3))))
    triple = np.cos(np.einsum("bpij,ij->bp", x[:, perm], tri[0])).mean(1)
    np.testing.assert_allclose(cycles(occ, tri)[0], [prob@power, prob@triple], atol=1.e-12)
    for n in (64, 128):
        basis, info = triangles(n)
        for tw in (0, 1):
            free(dict(n=n, tw=tw, spin="polar"), basis)
        L, groups, _, _ = geometry(n)
        G = groups["Bragg"][:2]
        unit = 2*np.pi * np.linalg.inv(G.T)
        a = np.array(list(product(range(-20, 21), repeat=2))) @ unit
        f = a @ np.linalg.inv(L)
        lattice = a[((f >= -1e-8) & (f < 1-1e-8)).all(1)]
        assert len(lattice) == n
        perfect = moments(lattice[None], basis)[0]
        np.testing.assert_allclose(perfect[0], 1, atol=1.e-12)
        np.testing.assert_allclose(perfect[1:, 0], 0, atol=1.e-12)
        x = lattice + rng.normal(size=lattice.shape) * .42
        y = x[rng.permutation(n)] + [1.6, -.7] + rng.integers(-4, 5, x.shape) @ L
        v = moments(np.stack([x, y]), basis)
        np.testing.assert_allclose(v[0], v[1], atol=1.e-12, rtol=0)
        if n == 64:
            rot = np.array([[.5, np.sqrt(.75)], [-np.sqrt(.75), .5]])
            np.testing.assert_allclose(moments((x@rot)[None], basis)[0], v[0], atol=1.e-12)
        # Ordered, mutually different particles. Test closure signs on all controls.
        k, idx, rev, W = basis
        q = k[idx] * np.where(rev, -1, 1)[..., None]
        np.testing.assert_allclose(q.sum(1), 0, atol=1.e-12)
        small = x[:7]
        labels = np.array(list(permutations(range(7), 3)))
        exact = np.cos(np.einsum("ija,kja->ik", small[labels], q)).mean(0) @ W.T
        np.testing.assert_allclose(moments(small[None], basis)[0, :, 1], exact, atol=1.e-12)
        w = np.array([1., -.05, 2., 1.])[:, None]
        z = weighted(w, np.broadcast_to(v[:1], (4, 1, 3, 4)))
        j = jack(z.sum(1))
        np.testing.assert_allclose(j[0, :3, :2], v[0, :, :2], atol=1.e-12)
        np.testing.assert_allclose(se(j), 0, atol=1.e-12)
        print(n, info, "passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("keys", nargs="*")
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--draws", type=int)
    parser.add_argument("--shift", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
    elif not args.keys:
        parser.error("give day-format bank keys or --selftest")
    for key in args.keys:
        result = measure(key, args.shift, args.draws)
        suffix = "shift_" if result["shifted"] else ""
        if args.draws is not None:
            suffix += str(args.draws)+"_"
        path = Path("motion/data", "star_"+suffix+key+".json")
        path.parent.mkdir(exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
        tmp.replace(path)
        print(path, result["estimate"]["starMinusTilted.triplet"],
              result["estimate"]["star.closure"], result["warnings"], flush=True)


if __name__ == "__main__":
    main()
