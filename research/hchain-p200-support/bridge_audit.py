"""Exact small-cell checks and H102 bounds for a purely imaginary singlet addition."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb


def amplitude(n, down, up, weight):
    # Change creation order from up/down at each site to all down then all up.
    modes = []
    charge = penalty = k = singles = 0
    for j in range(n):
        penalty += charge**2
        a, b = (up >> j) & 1, (down >> j) & 1
        charge += a + b - 1
        if a:
            modes.append(n + j)
        if b:
            modes.append(j)
        if a + b == 1:
            k += b * (singles % 2 == 0)
            singles += 1
    assert charge == 0 and singles % 2 == 0
    swaps = sum(v > w for i, v in enumerate(modes) for w in modes[i + 1 :])
    return Fraction((-1) ** (swaps + k), comb(singles // 2, k)) * weight**penalty


def raise_spin(config, j, n):
    # Apply c^dagger_(n+j) c_j in down-first Fock order.
    if not config & (1 << j) or config & (1 << (n + j)):
        return None
    sign = (-1) ** ((config & ((1 << j) - 1)).bit_count())
    config ^= 1 << j
    sign *= (-1) ** ((config & ((1 << (n + j)) - 1)).bit_count())
    return config | (1 << (n + j)), sign


def norm_by_charges(n, weight):
    total = 0
    for sites in product((-1, 0, 1), repeat=n):
        if sum(sites):
            continue
        cost = sum(sum(sites[:j]) ** 2 for j in range(n))
        total += (1 + sites.count(0) // 2) * weight ** (2 * cost)
    return total


def norm_cap(n):
    return sum(
        (m + 1) * comb(n, 2 * m) * comb(n - 2 * m, n // 2 - m)
        for m in range(n // 2 + 1)
    )


def exact(n, weight):
    sector = [sum(1 << j for j in s) for s in combinations(range(n), n // 2)]
    raised = defaultdict(Fraction)
    norm = 0
    for down, up in product(sector, repeat=2):
        b = amplitude(n, down, up, weight)
        assert b != 0
        norm += b * b
        for j in range(n):
            r = raise_spin(down | (up << n), j, n)
            if r is not None:
                output, sign = r
                raised[output] += sign * b
    assert len(raised) == comb(n, n // 2 + 1) ** 2
    assert not any(raised.values())
    assert norm == norm_by_charges(n, weight) <= norm_cap(n)
    if weight == 1:
        assert norm == norm_cap(n)
    print(n, weight, len(sector) ** 2, len(raised), "ok")


def large():
    # Assumptions on the one- and two-electron Frobenius norms and nuclear constant.
    n = 102
    hamiltonian = 430 + 2 * n * 74 + 2 * n * n * 20
    change2 = Fraction(norm_cap(n), 2**500)
    # Allow a conservative lower bound of 0.99 on the original squared norm.
    delta_total = 2 * hamiltonian * change2 * Fraction(100, 99)
    assert change2 < Fraction(1238, 10**105)
    assert delta_total < Fraction(108, 10**98)
    print("norm cap", norm_cap(n))
    print("squared addition bound", float(change2))
    print("total Ha bound", float(delta_total))
    print("microHa/atom bound", float(delta_total * 10**6 / n))
    assert sum(min(j, n - j) ** 2 for j in range(n)) == 88451


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    # Independent two-site sign checks including same-orbital crossings.
    assert amplitude(2, 1, 2, Fraction(1)) == amplitude(2, 2, 1, Fraction(1)) == -1
    assert (
        amplitude(2, 1, 1, Fraction(1, 2))
        == amplitude(2, 2, 2, Fraction(1, 2))
        == Fraction(-1, 2)
    )
    for n in (2, 4, 6, 8):
        for w in (Fraction(1), Fraction(1, 2)):
            exact(n, w)
    large()
