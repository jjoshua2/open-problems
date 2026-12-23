"""Spin-scalar cusp repair by disjoint edge sets. Exponential-cost reference only."""

import itertools

import numpy as np
from check import direct
from run import save

N = 8
pairs = list(itertools.combinations(range(N), 2))


def basis(k):
    return list(map(frozenset, itertools.combinations(range(N), k)))


states = basis(4)
raising = np.array([[a < b for a in states] for b in basis(5)], float)


def swap(i, j):
    return np.array(
        [states.index(s ^ {i, j} if (i in s) != (j in s) else s) for s in states]
    )


perms = {ij: swap(*ij) for ij in pairs}


def triplet(a, ij):
    return (a + a[perms[ij]]) / 2


def repair(psi, x, d, rs, gate=True):
    # Separate sums over matchings. Overlaps are excluded, disjoint projectors commute.
    R = 2.2
    r = np.linalg.norm(x[:, None] - x, axis=2)
    edges = []
    for i, j in pairs:
        t = r[i, j]
        if t >= R:
            continue
        other = [k for k in range(N) if k != i and k != j]
        weights = t / r[[i, j]][:, other]
        w = 1 / (1 + (weights**4).sum()) if gate else 1.0
        change = w * np.expm1(
            (rs / (d + 1) - rs / (d - 1)) * t * (1 - (t / R) ** 2) ** 3
        )
        edges.append(((i, j), change))

    def evaluate(v, start, used):
        result = v.copy()
        for l in range(start, len(edges)):
            ij, z = edges[l]
            if used.isdisjoint(ij):
                result += evaluate(z * triplet(v, ij), l + 1, used.union(ij))
        return result

    return evaluate(psi, 0, set()), len(edges)


def bare(x, site, d, rs):
    r = np.linalg.norm(x[:, None] - x, axis=2)
    y = x + 0.08 * ((x[:, None] - x) * np.exp(-r * r)[:, :, None]).sum(1)
    J = np.exp(
        -rs / (d - 1) * 1.3 / 6 * np.tril(np.maximum(1 - r / 1.3, 0) ** 6, -1).sum()
    )
    a = np.exp(-0.67 * ((y[:, None] - site) ** 2).sum(2))
    vals = []
    for s in states:
        order = sorted(s) + sorted(set(range(N)) - s)
        parity = (-1) ** sum(i > j for i, j in itertools.combinations(order, 2))
        vals.append(J * parity * direct(a[order]))
    return np.array(vals)


def run(d, rs):
    rng = np.random.default_rng(693 + d)
    site = 1.55 * np.array(list(itertools.product(range(2), range(4))), float)
    if d == 3:
        site = np.c_[site, rng.normal(size=N) * 0.4]
    x = site + rng.normal(size=site.shape) * 0.19
    dx = x[0] - x[4]
    dx /= np.linalg.norm(dx)
    mid = (x[0] + x[4]) / 2
    steps = np.arange(1, 8) * 1.0e-4
    vals = []
    res = 0
    for t in steps:
        x[0] = mid + t * dx / 2
        x[4] = mid - t * dx / 2
        phi = bare(x, site, d, rs)
        fixed, num = repair(phi, x, d, rs)
        vals.append([phi, repair(phi, x, d, rs, False)[0], fixed])
        res = max(res, np.linalg.norm(raising @ fixed) / np.linalg.norm(fixed))
    a = np.array(vals)
    b = (a + a[:, :, perms[0, 4]]) / 2

    def slope(z):
        return np.polynomial.polynomial.polyfit(
            steps, np.log(np.linalg.norm(z, axis=2)), 4
        )[1]

    slopes = np.stack([slope(a - b), slope(b / steps[:, None, None])], 1)
    # Simultaneous coordinate-spin exchange on two noncoincident rows.
    y = x.copy()
    y[[2, 6]] = y[[6, 2]]
    v = repair(bare(y, site, d, rs), y, d, rs)[0]
    fermion = np.linalg.norm(v + fixed[perms[2, 6]]) / np.linalg.norm(fixed)
    target = rs / (d + np.array([-1.0, 1.0]))
    assert abs(slopes[-1] - target).max() < 1e-4 and max(res, fermion) < 1e-11
    return dict(
        d=d,
        rs=rs,
        edges=num,
        raising=res,
        fermion=fermion,
        target=target,
        bare_plain_gated=slopes,
    )


if __name__ == "__main__":
    results = [run(2, 32), run(3, 90)]
    print(results)
    save("channels", results)
