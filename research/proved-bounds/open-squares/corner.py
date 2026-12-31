"""Proved lowest energy of a small open cell of up to 16 sites, by two Cholesky factorisations.

Every spin multiplet has a state with S^z = 0, so that sector is enough. States that are even or odd when all spins
are turned over, (|s> +- |not s>) / sqrt 2, give two matrices with entries H(s, t) +- H(s, not t). If the Cholesky factorisation of
the computed matrix H - e runs through, then H - e >= - g tr(H - e) with g = u k / (1 - u k), u = 2^-53, k = n + 1
(S. M. Rump, BIT 46 (2006) 433), whatever the order of the additions. We use k = 2 n + 10, which leaves room for divisions
that the library replaces by products with a reciprocal. The entries of 4 H are
integers times the couplings, so each stored entry is right to a few units in the last place.

    python3 corner.py 0 1/5 3/10 2/5 1/2          writes certificates/corners.json
"""
import json
import os
import sys
from fractions import Fraction
import relax                      # sets the number of threads before numpy is loaded
import numpy as np
from scipy.linalg import lapack
import cells
from exact import bonds, energy

HERE = os.path.dirname(os.path.abspath(__file__))
U = 2.0**-53


def matrix(n, pairs, sign):
    """4 H in the even or odd half of the sector S^z = 0; states are named by the member whose last spin is down."""
    states = np.array([s for s in range(1 << (n - 1)) if s.bit_count() == n // 2])
    H = np.zeros((len(states),) * 2, order="F")
    at = np.arange(len(states))
    for a, b, J in pairs:
        same = ((states >> a) ^ (states >> b)) & 1 == 0
        H[at, at] += np.where(same, J, -J)
        i = at[~same]
        to = states[i] ^ (1 << a | 1 << b)
        turned = to >> (n - 1) & 1 == 1
        H[np.searchsorted(states, np.where(turned, to ^ ((1 << n) - 1), to)), i] += np.where(turned, 2 * sign, 2) * J
    return H


def floor(n, pairs):
    """Proved lower bound on the total energy."""
    guess = energy(n, pairs) - 1e-6
    most = 4 * (sum(abs(J) for _, _, J in pairs) + abs(guess))
    lost = 0.0
    for sign in (1, -1):
        H = matrix(n, pairs, sign)
        m = len(H)
        H[np.arange(m), np.arange(m)] -= 4 * guess
        trace = np.trace(H) * (1 + 1e-10)
        _, info = lapack.dpotrf(H, lower=1, overwrite_a=1, clean=0)
        assert info == 0, "not positive"
        g = U * (2 * m + 10) / (1 - U * (2 * m + 10))
        # Rounding of the entries: each is a sum of at most len(pairs) + 1 terms of total size `most`, and a row has
        # at most len(pairs) + 1 of them.
        entries = 4 * U * (len(pairs) + 4) * most * (len(pairs) + 1)
        lost = max(lost, 1.01 * g * trace + entries)
    return guess - lost / 4 - 1e-14 * abs(guess)


if __name__ == "__main__":
    path = os.path.join(HERE, "certificates", "corners.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    for value in sys.argv[1:]:
        pairs = bonds(4, 4, float(Fraction(value)))
        out[value] = floor(16, pairs)
        print("4x4 open, J2 =", value, "proved", out[value], "per site", out[value] / 16, "exact", energy(16, pairs), flush=True)
        json.dump(out, open(path, "w"), indent=1)
