"""Write exact deterministic research upper bounds. No third-party packages."""
import csv
import sys
from fractions import Fraction as F

from transfer import direct, exp_interval
from exchange import exchange

FHA = 10**15
# Previous total binding lower in femtohartree, by ascending chain length.
# See README for primary sources and the earlier successful compact trial.
PRIOR = {
    10: [6038198794, 19495510000, 32626980000, 40090760000, 51565480000],
    15: [563962074, 1710729501, 2858593069, 4006519398, 5154453030],
}


def up(x):
    assert isinstance(x, F)
    return -((-x.numerator * FHA) // x.denominator)


def bound(R, N, quad=True):
    norm, expr = direct(R, N, quad)
    lo, hi = exp_interval(2*R)
    assert all(d % R == 0 for d in expr)
    bare = sum(c*(hi if c > 0 else lo)**(d//R) for d, c in expr.items())
    mass, cost, _ = exchange(R, N)
    assert norm > mass >= 0 and bare + cost < 0
    # Numerator is negative. A denominator upper gives a quotient upper.
    return up((bare + cost)/(norm + mass)), up(cost)


def rows():
    for R in (10, 15):
        for N in range(2, 11, 2):
            old = PRIOR[R][N//2-1]
            pp, cost = bound(R, N, False)
            full, _ = bound(R, N)
            assert full < min(pp, -old)
            yield R, N, old, -pp, cost, -full, -N//2*FHA + full


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(("R", "N", "prior_binding_lo_fHa", "dipole_binding_lo_fHa",
                  "exchange_numerator_hi_fHa", "binding_lo_fHa", "energy_hi_fHa"))
    out.writerows(rows())
