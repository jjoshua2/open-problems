"""Sampling-free per-site energy for a scalar positive Gutzwiller state.

psi = exp(-g D) in a fixed (N_up, N_down) Fock sector. D counts double
occupancies. Applies to a constant reference amplitude in the verifier's
spin-block basis, never to a projected Slater determinant. Unit hopping
with signed boundaries, on-site U, no other terms. See audit/followup.
"""
from collections import Counter
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path
import argparse
import hashlib
import json
import sys

STATE = "7d75eab0fcba98c489ca5080824676968649a08940e948182c08eafd5ba3b124"
PARAMS = "92a04de70a19304bc6e83d15ec1a302e742c2108370c57dce5ce614dca70f4bd"
INSTANCE = "9440946bc1eed98d95ba836d5b427616d7a2198430948c54ad3ec19d8b2c5985"


@lru_cache(maxsize=256)
def parity(n, a, m):
    """Mean fermion sign conditional on one directed hop of an a-particle species."""
    if a == 0 or a == n:
        return Fraction(0)
    num = sum((-1)**k * comb(m, k) * comb(n-2-m, a-1-k)
              for k in range(max(0, a-1-(n-2-m)), min(m, a-1)+1))
    return Fraction(num, comb(n-2, a-1))


def bounds(n, up, dn, u, g, bonds, precision=48):
    """Interval for the normalized Rayleigh quotient per site, returned as exact fractions."""
    if n < 2 or not 0 <= up <= n or not 0 <= dn <= n or precision < 24:
        raise ValueError("Invalid sector or precision")
    by_span = Counter()
    for i, j, sign in bonds:
        if i == j or not (0 <= i < n and 0 <= j < n) or sign not in (-1, 1):
            raise ValueError("Expected signed nearest-neighbour bonds")
        by_span[abs(i-j)-1] += sign

    # For a directed hop of species a, the endpoint probability is
    # a(n-a)/(n(n-1)). Given D=d, the two other-spin occupancies are
    # independent, with probabilities d/a and (b-d)/(n-a). Multiplying
    # cancels both denominators. Expand the ratio q^(D'-D) by powers.
    size = 2*min(up, dn)+2
    z = [0]*size
    h = [Fraction(0)]*size
    for d in range(max(0, up+dn-n), min(up, dn)+1):
        w = comb(up, d)*comb(n-up, dn-d)
        z[2*d] = w
        h[2*d] = w*Fraction(u)*d
    for a, b in ((up, dn), (dn, up)):
        net = sum(s*parity(n, a, m) for m, s in by_span.items())
        factor = -2*Fraction(net, n*(n-1))
        for d in range(max(0, a+b-n), min(a, b)+1):
            w = z[2*d]*factor
            empty = n-a-b+d
            if d:
                h[2*d-1] += w*d*empty
            h[2*d] += w*((a-d)*empty + d*(b-d))
            h[2*d+1] += w*(a-d)*(b-d)

    # Decimal.exp is correctly rounded. Bracket it by its neighbours, then
    # evaluate polynomial bounds with integer arithmetic, using one common
    # denominator per polynomial. This avoids cancellation near half filling.
    with localcontext() as ctx:
        ctx.prec = precision
        value = Decimal(g).copy_negate().exp()
        if not value.is_normal():
            raise ValueError("g outside the supported exponential range")
        lo, hi = Fraction(value.next_minus()), Fraction(value.next_plus())

    def polynomial(coeff, q):
        from math import lcm
        scale = lcm(*(c.denominator for c in coeff))
        top, bot = 0, 1
        for c in reversed(coeff):
            top = top*q.numerator + c.numerator*(scale//c.denominator)*bot
            bot *= q.denominator
        return Fraction(top, scale*(bot//q.denominator))

    pos = [max(0, c) for c in h]
    neg = [min(0, c) for c in h]
    energies = (polynomial(pos, lo) + polynomial(neg, hi),
                polynomial(pos, hi) + polynomial(neg, lo))
    norms = (n*polynomial(z, lo), n*polynomial(z, hi))
    quotients = [t/s for t in energies for s in norms]
    return min(quotients), max(quotients)


def decimal_out(x, rounding):
    with localcontext() as ctx:
        ctx.prec = 32
        ctx.rounding = rounding
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def check85(root):
    import numpy as np
    from qrec_verify.hamiltonians import square_bonds
    for file, sha in (("state.py", STATE), ("params.npz", PARAMS), ("instance.json", INSTANCE)):
        if hashlib.sha256((root/file).read_bytes()).hexdigest() != sha:
            raise ValueError(f"Unexpected PR 85 input {file}")
    inst = json.loads((root/"instance.json").read_text())
    with np.load(root/"params.npz", allow_pickle=False) as params:
        g = float(params["g"].item())
    n, a, u = inst["n_sites"], inst["params"]["Nf"], inst["params"]["U"]
    bonds = square_bonds(8, 48, ("P", "P"))[0]
    if (n, a, u, g, len(bonds)) != (384, 176, 8, 2.0, 768):
        raise ValueError("Unexpected state or geometry")
    lo, hi = bounds(n, a, a, u, g, bonds)
    return dict(pr=85, instance=inst["instance_id"], state_sha256=STATE, checkpoint_sha256=PARAMS,
                instance_sha256=INSTANCE, g=g, n_up=a, n_down=a, bonds=len(bonds),
                energy_per_site_lower=decimal_out(lo, ROUND_FLOOR),
                energy_per_site_upper=decimal_out(hi, ROUND_CEILING),
                quantity="Rayleigh quotient per site of the mathematical trial state")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"verifier"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="Folder of pinned PR 85 inputs")
    print(json.dumps(check85(parser.parse_args().inputs), indent=2))
