"""Small exhaustive checks of the sector cost and the Lagrangian lower bound."""

from collections import Counter
from itertools import product

import numpy as np
from sector_cost import cost_profile
from sector_dp import costs, evaluate, optimize, solve, tails


def check(seed):
    rng = np.random.default_rng(seed)
    # Four sites, vacuum to four electrons. Include repeated spin sectors.
    layers = [
        [(0, 0)],
        [(0, 0), (1, 1), (2, 0)],
        [(1, 1), (2, 0), (2, 0), (2, 2), (3, 1)],
        [(2, 0), (3, 1), (4, 0)],
        [(4, 0)],
    ]
    data = []
    for row in layers:
        values = rng.random(len(row))
        data.append(
            sorted(
                (
                    (float(v), n, s)
                    for v, (n, s) in zip(values / values.sum(), row, strict=True)
                ),
                reverse=True,
            )
        )
    w, c = tails(data), costs(data)
    plans = []
    for ranks in product(*(range(1, len(r) + 1) for r in data)):
        mults = [
            Counter((n, s) for _, n, s in row[:k])
            for k, row in zip(ranks, data, strict=True)
        ]
        val, size = evaluate(ranks, w, c)
        assert sum(cost_profile(mults)["sz_coefficients"]) == size
        assert (
            abs(
                val
                - sum(
                    v for row, k in zip(data, ranks, strict=True) for v, _, _ in row[k:]
                )
            )
            < 1e-14
        )
        plans.append((ranks, val, size))
    for cap in (2, 3, 5):
        feasible = [r for r in plans if max(r[0]) <= cap]
        for lam in [0.0, 1.0e-3, 0.01, 0.06, 0.5]:
            rr, obj = optimize(w, c, cap, lam)
            brute = min(x + lam * y for _, x, y in feasible)
            assert abs(obj - brute) < 1e-13 and max(rr) <= cap
        baseline, _, limit = feasible[len(feasible) // 2]
        rr, info = solve(w, c, cap, limit, baseline)
        optimum = min(x for _, x, y in feasible if y <= limit)
        assert info["lower"] <= optimum + 1e-13 and optimum <= info["loss"] + 1e-13
        assert evaluate(rr, w, c)[1] <= limit and max(rr) <= cap


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for seed in range(40):
        check(seed)
    print(
        "40 spectra, 1800 layouts, 600 Lagrangian minima and 120 constrained optima checked"
    )
