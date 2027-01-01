#!/usr/bin/env python3
"""Independent weighted-row and seam-filter appendix. Run after check.py."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from collections import Counter
from math import comb
import sys


def require(ok):
    if not ok:
        raise ValueError("stronger transfer check failed")


def weighted(w):
    amp = {}
    txt = (w / "taper20O-10.txt").read_bytes()
    bounds = (w / "taper20O-10.bounds").read_bytes()
    print("weighted_inputs", sha256(txt).hexdigest(), sha256(bounds).hexdigest())
    reps = 0
    for line in txt.splitlines():
        x, v = map(int, line.split())
        require(0 <= x < 1 << 20 and x.bit_count() == 10 and v > 0)
        rev = int(f"{x:020b}"[::-1], 2)
        orbit = {x, rev, x ^ 1048575, rev ^ 1048575}
        require(min(orbit) == x)
        for y in orbit:
            require(y not in amp)
            amp[y] = v
        reps += 1
    require(len(amp) == comb(20, 10))
    terms = [(3 << j, min(j+1, 19-j)) for j in range(19)]
    require(sum(wt for _, wt in terms) == 100)
    lower, upper = map(int, bounds.split())
    require(upper == lower+1)
    exchanges = 0
    for x, v in amp.items():
        raw = 0
        for edge, wt in terms:
            if (x & edge).bit_count() == 1:
                raw -= wt*(v + 2*amp[x ^ edge])
                exchanges += 1
            else:
                raw += wt*v
        require(lower*v <= (raw << 36) <= upper*v)
    require(exchanges == 38*comb(18, 9))
    coverage = Counter()
    for start in range(200):
        for j, (_, wt) in enumerate(terms):
            coverage[(start+j) % 200] += wt
    require(coverage == Counter({e: 100 for e in range(200)}))
    print("weighted_rows", reps, len(amp), exchanges, lower, upper)
    return Q(lower, 1 << 36)


def matrix(f):
    return [[f(i, j) for j in range(4)] for i in range(4)]


def mul(a, b):
    return matrix(lambda i, j: sum(a[i][k]*b[k][j] for k in range(4)))


def reduce_b(a):
    # Twice the one-site expectation over an external maximally mixed site.
    return [[a[2*i][2*j]+a[2*i+1][2*j+1] for j in range(2)] for i in range(2)]


def filters():
    bond = [[1,0,0,0], [0,-1,2,0], [0,2,-1,0], [0,0,0,1]]
    f = matrix(lambda i, j: 6*(i == j)-bond[i][j])
    require(reduce_b(mul(f, f)) == [[78,0],[0,78]])
    require(reduce_b(mul(mul(f, bond), f)) == [[-84,0],[0,-84]])
    require(mul(bond, bond) == matrix(lambda i, j: 3*(i == j)-2*bond[i][j]))
    for s in (0, 1):
        for t in (0, 1):
            x = matrix(lambda i, j: int(i//2 == s and j//2 == t and i%2 == j%2))
            require(reduce_b(mul(mul(f, x), f)) ==
                    [[70*(i == s and j == t)+4*(s == t and i == j) for j in range(2)] for i in range(2)])
    signs = [1,1,-1,-1]
    require(all(signs[i]*signs[j]*f[i][j] >= 0 for i in range(4) for j in range(4)))
    seams = list(range(19, 199, 20))
    touched = {j+d for j in seams for d in (-1, 0, 1)}
    require(len(seams) == 9 and len(touched) == 27 and min(touched) >= 0 and max(touched) < 199)
    gain = Q(42, 39) - 2*3*(1-Q(35, 39))
    require(gain == Q(6, 13))
    print("seam_gain", gain)
    return 9*gain


def main(w, report):
    lines = report.read_text().splitlines()
    require(lines[-1] == "PASS full")
    o20, = [x.split() for x in lines if x.startswith("sector 20O 10 ")]
    require(list(map(int, (w/"20O-10.bounds").read_text().split())) == list(map(int, o20[-2:])))
    lower = 2*weighted(w)
    upper = 10*Q(int(o20[-1]), 1 << 80) - filters()
    for tag in ("200O", "200P"):
        lo = lower - int(tag == "200O")
        old, = [x.split() for x in lines if x.startswith("large "+tag+" ")]
        require(Q(old[2]) < lo < upper < Q(old[3]))
        print("strong", tag, lo, upper, lo/800, upper/800)
    print("PASS weighted and filtered")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
