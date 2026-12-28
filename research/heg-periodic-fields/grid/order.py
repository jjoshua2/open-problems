"""Polarized HEG charge power and distant bond order on day-format banks."""

import json
import sys
from pathlib import Path

import numpy as np


CUT = 2.4


def geometry(n):
    """Row vectors, lengths in rs. Match release/run.py without loading a sampler."""
    if n not in (64, 128):
        raise ValueError(n)
    unit = np.array([[1, 0], [0.5, np.sqrt(0.75)]]) * np.sqrt(2 * np.pi / np.sqrt(3))
    U = np.array([[12, -8], [-2, 12]]) if n == 128 else 8 * np.eye(2)
    L = U @ unit
    # A displacement shorter than this has both fractional components inside
    # (-1/2,1/2). No minimum-image assumption outside the circle is needed.
    safe = 0.5 / np.linalg.norm(np.linalg.inv(L), axis=0).max()
    edges = [4.8, 5.6, 6.4] + ([7.8, 9.2] if n == 128 else [])
    assert 2 * CUT <= edges[0] and edges[-1] < safe
    B = 2 * np.pi * np.linalg.inv(L.T)
    G = 2 * np.pi * np.linalg.inv(unit.T)
    star = np.vstack([G, G.sum(0)])
    h = np.array([(i, j) for i in range(32) for j in range(-31, 32) if (i, j) > (0, 0)])
    assert 32 * np.linalg.svd(B, compute_uv=False).min() > 4.05
    k = h @ B
    r = np.linalg.norm(k, axis=1)
    delta = np.linalg.norm(k[:, None] - np.vstack([star, -star]), axis=2)
    on = delta.min(1) < 1e-8
    assert on.sum() == 3
    groups = dict(
        minimum=k[r < r.min() + 1e-8],
        quarter=G[1:2] / 4,
        half=G[:1] / 2,
        offAxis=G[:1] / 2 + G[1:2] / 4,
        Bragg=star,
        background=k[(r >= 3.55) & (r < 4.05) & ~on],
    )
    labels = np.vstack(list(groups.values())) @ np.linalg.inv(B)
    np.testing.assert_allclose(labels, np.rint(labels), atol=1e-8, rtol=0)
    return L, groups, edges, safe


def frames(x, L, groups, edges, harmonics=(4, 6)):
    """One block of unweighted sufficient statistics, one row per draw."""
    t, n = x.shape[:2]
    q = np.vstack(list(groups.values()))
    rho = np.exp(1j * (x @ q.T)).mean(1)
    powers = np.split(abs(rho) ** 2, np.cumsum(list(map(len, groups.values())))[:-1], 1)
    rows = {name: v.mean(1) for name, v in zip(groups, powers)}
    for i, v in enumerate(powers[list(groups).index("Bragg")].T):
        rows[f"Bragg{i}"] = v

    i, j = np.triu_indices(n, 1)
    frac = x @ np.linalg.inv(L)
    df = frac[:, i] - frac[:, j]
    dx = (df - np.rint(df)) @ L
    r2 = np.einsum("tij,tij->ti", dx, dx)
    u, b = np.nonzero(r2 < CUT**2)
    a, c = u * n + i[b], u * n + j[b]
    z = dx[u, b, 0] + 1j * dx[u, b, 1]
    if (r2[u, b] == 0).any():
        raise ValueError("coincident particles")
    phase2 = z**2 / r2[u, b]

    def local(v=None):
        y = np.bincount(a, weights=v, minlength=t * n)
        return (y + np.bincount(c, weights=v, minlength=t * n)).reshape(t, n)

    count = local()
    rows["neighbors"] = count.mean(1)
    rows["isolated"] = (count == 0).mean(1)
    bond = {}
    for m in harmonics:
        if m <= 0 or m % 2:
            raise ValueError("Undirected bonds require positive even harmonics")
        p = phase2 ** (m // 2)
        # Both ends give the same phase for even m. Empty neighborhoods give 0.
        A = (local(p.real) + 1j * local(p.imag)) / count.clip(1)
        bond[m] = A
        rows[f"local{m}"] = (abs(A) ** 2).mean(1)
        rows[f"global{m}"] = abs(A.mean(1)) ** 2
    for lo, hi in zip(edges, edges[1:]):
        name = f"r{lo}_{hi}"
        f, b = np.nonzero((lo**2 <= r2) & (r2 < hi**2))
        rows[name + ".pairs"] = np.bincount(f, minlength=t)
        for m, A in bond.items():
            left, right = A[f, i[b]], A[f, j[b]]
            mean = (left + right) / 2
            for label, v in [
                ("real", mean.real),
                ("imag", mean.imag),
                ("product", (left * right.conj()).real),
            ]:
                rows[f"{name}.{label}{m}"] = np.bincount(f, weights=v, minlength=t)
    return rows


def ratios(chains, edges, harmonics=(4, 6)):
    """Return full and delete-one-chain estimates. Each input is a chain sum."""
    def total(v):
        return np.r_[v.sum(), v.sum() - v]

    def cross(v):
        return total(v) ** 2 - total(v**2)

    mass = total(chains["mass"])
    if mass.min() <= 0:
        raise ValueError("nonpositive signed mass")
    out = {k: total(v) / mass for k, v in chains.items() if "." not in k and k != "mass"}
    for lo, hi in zip(edges, edges[1:]):
        prefix = f"r{lo}_{hi}."
        d = chains[prefix + "pairs"]
        norm, joint = total(d), cross(d)
        if min(norm.min(), joint.min()) <= 0:
            raise ValueError("nonpositive pair mass")
        out[prefix + "pairs"] = norm / mass
        for m in harmonics:
            a = cross(chains[prefix + f"real{m}"]) + cross(chains[prefix + f"imag{m}"])
            raw = total(chains[prefix + f"product{m}"]) / norm
            out[prefix + f"raw{m}"] = raw
            out[prefix + f"axis{m}"] = a / joint
            out[prefix + f"connected{m}"] = raw - a / joint
    return out


def stats(v):
    return [float(v[0]), float(v[1:].std() * np.sqrt(len(v) - 2))]


def measure(key, draws=128, alternative=None):
    """Read one day sample bank from the research root. No executable evaluator needed."""
    d = json.loads(Path(f"day/data/{key}.json").read_text())
    n, tw = d["n"], d["tw"]
    if not d["valid"] or d["name"] != key or d["spin"] not in ("polar", "gasP"):
        raise ValueError(f"Expected a valid polarized bank for {key}")
    assert tw in (0, 1) and d["p"][101] == tw and d["p"][104] == 1
    L, groups, edges, safe = geometry(n)
    c, t = d["chainCount"], d["count"]
    if c < 3 or min(t, draws) < 2:
        raise ValueError("Need at least three chains and two draws per chain")
    take = np.linspace(0, t, min(t, draws), endpoint=False, dtype=int)
    with np.load(f"work/day/{key}.npz", allow_pickle=False) as bank:
        full = bank["x"]
        assert full.shape == (c, t, n, 2) and full.dtype == np.float64
        x = np.ascontiguousarray(full[:, take]).reshape(-1, n, 2)
        del full
        rows = bank["rows"] if alternative is None else alternative
        assert rows.shape == (c, t, 8) and rows.dtype == np.float64
        w = rows[:, take, 0]
    if not np.isfinite(x).all() or not np.isfinite(w).all():
        raise ValueError("nonfinite samples")
    if d["spin"] == "gasP":
        assert d["up"] == n and (w == 1).all()
    blocks = [frames(x[j:j+32], L, groups, edges) for j in range(0, len(x), 32)]
    weighted = {k: w * np.concatenate([z[k] for z in blocks]).reshape(w.shape)
                for k in blocks[0]}
    weighted["mass"] = w

    def reduce(rows, cols):
        return ratios({k: v[rows, cols].sum(1) for k, v in weighted.items()}, edges)

    allrows = slice(None)
    estimates = reduce(allrows, allrows)
    splits = {}
    half = len(take) // 2
    checks = ["Bragg", "global6", "r5.6_6.4.connected6"]
    for name, left, right in [
        ("time", (allrows, slice(half)), (allrows, slice(-half, None))),
        ("starts", (slice(None, None, 2), allrows), (slice(1, None, 2), allrows)),
    ]:
        if name == "starts" and (c % 2 or c < 6):
            continue
        try:
            a, b = reduce(*left), reduce(*right)
            splits[name] = {k: stats(a[k] - b[k]) for k in checks}
        except ValueError as error:
            splits[name] = {"invalid": str(error)}
    return dict(
        key=key, n=n, rs=d["rs"], spin=d["spin"], twist=f"1{tw}",
        fit=d.get("fit"), seed=d["seed"], chainCount=c, drawsPerChain=len(take),
        chargeUnits="S(q)/N", qUnits="q*rs", distanceUnits="r/rs",
        qCount={k: len(v) for k, v in groups.items()},
        qVectors={k: v.tolist() for k, v in groups.items() if k != "background"},
        backgroundRange=[3.55, 4.05], cutoff=CUT, radialEdges=edges, safeRadius=float(safe),
        weightESS=float(w.mean()**2 / (w**2).mean()),
        negative=float((w < 0).mean()), maxRelativeWeight=float(abs(w / w.mean()).max()),
        minLeaveOneMass=float((1 - w.sum(1) / w.sum()).min()),
        estimate={k: stats(v) for k, v in estimates.items()}, splits=splits,
    )


def selftest():
    """No saved bank needed. Include a skew torus and a signed centering check."""
    rng = np.random.default_rng(674321)
    for n in (64, 128):
        L, groups, edges, safe = geometry(n)
        unit = 2 * np.pi * np.linalg.inv(groups["Bragg"][:2].T)
        g = np.array([(i, j) for i in range(-20, 21) for j in range(-20, 21)])
        u = g @ unit @ np.linalg.inv(L)
        sites = g[((u >= -1e-9) & (u < 1 - 1e-9)).all(1)] @ unit
        assert len(sites) == n
        a = frames(sites[None], L, groups, edges)
        for k, target in dict(Bragg=1, minimum=0, background=0, neighbors=6,
                              local6=1, global6=1, local4=0).items():
            np.testing.assert_allclose(a[k], target, atol=1e-12)
        x = sites + rng.normal(size=sites.shape) * 0.39
        y = x[rng.permutation(n)] + rng.integers(-6, 7, size=x.shape) @ L + [1.2, -0.9]
        b = frames(np.stack([x, y]), L, groups, edges)
        for v in b.values():
            np.testing.assert_allclose(v[0], v[1], atol=1e-9, rtol=1e-10)
        # Explicitly enumerate image distances for the two supported tori.
        df = x @ np.linalg.inv(L)
        df -= np.floor(df)
        shifts = np.array([(i, j) for i in range(-2, 3) for j in range(-2, 3)])
        d = (df[:, None] - df[None, :])[:, :, None] + shifts
        d = np.linalg.norm(d @ L, axis=-1).min(-1)
        assert edges[-1] < safe
        for lo, hi in zip(edges, edges[1:]):
            count = ((lo <= d) & (d < hi)).sum() // 2
            assert b[f"r{lo}_{hi}.pairs"][0] == count
        w = np.array([1.0, 2.0, -0.1, 1.0])
        z = {k: v[0] * w for k, v in a.items()}
        result = ratios(dict(z, mass=w), edges)
        for lo, hi in zip(edges, edges[1:]):
            np.testing.assert_allclose(result[f"r{lo}_{hi}.connected6"], 0, atol=1e-12)
        # Each chain has a different director and unit raw sixfold power.
        for k in z:
            if k.endswith("real6"):
                z[k] *= [1, -1, 1, -1]
        result = ratios(dict(z, mass=w), edges)
        adj = np.array([1, -1, 1, -1])
        den = sum(w[i]*w[j] for i in range(4) for j in range(4) if i != j)
        num = sum(w[i]*w[j]*adj[i]*adj[j] for i in range(4) for j in range(4) if i != j)
        np.testing.assert_allclose(result["r5.6_6.4.connected6"][0], 1 - num/den)
    print("Grid order controls passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest()
    else:
        print(json.dumps({k: measure(k) for k in sys.argv[1:]}, allow_nan=False, indent=1))
