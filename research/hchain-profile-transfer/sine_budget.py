"""Spend a squared-rank budget on a sine envelope for open SU(2) chains.

Only the number of sites and the rank budget are required. A fixed maximum
can be supplied if memory per bond matters more than aggregate storage.
"""

import argparse
import math


def boundary(j, cap):
    """A minimal basis on j orbitals has at most binomial(2j+1,j) multiplets."""
    # Stop expanding the binomial once we know it cannot be the active limit.
    if j >= cap.bit_length():
        return cap
    return min(cap, math.comb(2 * j + 1, j))


def flat_budget(n, rank, fraction=97):
    if not isinstance(n, int) or n < 2 or not isinstance(rank, int) or rank < 1:
        raise ValueError("positive rank and at least two sites required")
    if not isinstance(fraction, int) or not 1 <= fraction <= 100:
        raise ValueError("integer percentage in [1,100] required")
    return (
        fraction * sum(boundary(min(i, n - i), rank) ** 2 for i in range(1, n)) // 100
    )


def allocate(n, budget, peak=None, edges=None):
    """Return (scale in thousandths, rank requests) using integer budget checks.

    Use a scale of None if all ranks are already saturated. The outer two
    requests per end are fixed at their physical limits unless overridden.
    """
    if not isinstance(n, int) or n < 2 or not isinstance(budget, int) or budget < n - 1:
        raise ValueError("need at least one multiplet per cut")
    if peak is not None and (not isinstance(peak, int) or peak < 1):
        raise ValueError("peak must be a positive integer")
    if edges is not None and len(edges) != n - 1:
        raise ValueError("edge overrides require a full reference profile")
    cap = min(math.isqrt(budget), peak or budget)
    distance = [min(i, n - i) for i in range(1, n)]
    weights = [math.sqrt(math.sin(math.pi * j / n)) for j in distance]
    upper = [boundary(j, cap) for j in distance]
    fixed = {}
    for i, j in enumerate(distance):
        if j <= 2:
            k = edges[i] if edges is not None else boundary(j, peak or 10)
            # Stored source layouts can have redundant states in boundary tensors.
            # Respect those explicit requests while enforcing the peak and total.
            if not isinstance(k, int) or not 1 <= k <= cap:
                raise ValueError("infeasible edge")
            fixed[i] = k

    def ranks(m):
        return [
            fixed[i] if i in fixed else min(u, max(1, math.floor(m * w / 1000)))
            for i, (w, u) in enumerate(zip(weights, upper, strict=True))
        ]

    def feasible(m):
        return sum(r * r for r in ranks(m)) <= budget

    if not feasible(0):
        raise ValueError("insufficient budget with fixed edges")
    maxes = [fixed.get(i, u) for i, u in enumerate(upper)]
    if sum(r * r for r in maxes) <= budget:
        return None, maxes
    # Infinite precision and no clipping would give scale^2 = B*tan(pi/(2N)).
    a, b = 0, 1 + math.ceil(1000 * math.sqrt(budget * math.tan(math.pi / (2 * n))))
    while feasible(b):
        a, b = b, 2 * b
    while b > a + 1:
        m = (a + b) // 2
        if feasible(m):
            a = m
        else:
            b = m
    return a, ranks(a)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("n", type=int)
    p.add_argument("rank", type=int)
    p.add_argument("--percent", type=int, default=97)
    p.add_argument("--peak", type=int)
    args = p.parse_args()
    budget = flat_budget(args.n, args.rank, args.percent)
    m, caps = allocate(args.n, budget, args.peak)
    print(
        "scale",
        None if m is None else m / 1000,
        "peak",
        max(caps),
        "spent",
        sum(x * x for x in caps),
        "budget",
        budget,
    )
    print(",".join(map(str, caps)))
