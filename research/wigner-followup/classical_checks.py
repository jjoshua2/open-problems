"""Independent arithmetic and periodic stress tests for the classical review.
Run with Python 3.11+ and assertions. No package dependencies.
Optional arguments are the roots of the index and OpenAI/math checkouts.
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import ceil, cos, erfc, exp, fsum, hypot, log, pi, sqrt
from pathlib import Path
from sys import argv

if not __debug__:
    raise SystemExit("Run without -O.")
if len(argv) not in (1, 3):
    raise SystemExit("usage: python3 classical_checks.py [INDEX MATH]")

if len(argv) == 3:
    tri = Path(argv[2]) / "lean/OAI/Analysis/Triangular"
    tex = Path(argv[2]) / "preprints/An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026/build/main.tex"
    files = {
        Path(argv[1]) / "research/wigner-gaussian/RIGIDITY.md": "1ba3fa90f6090583c1a0b080f729b465fd0ce96b45bb240a4d5aa68ecab2d9e7",
        tex: "bfa619a454d49596b65f310f0bfdce3ae3f5ed6545bd9058d0c6316843ded2a6",
        tri / "Basic.lean": "4db2c90913a9872cdffa5151c80b6d2353f5303d948c7c8fd004b528e4a5d0a4",
        tri / "Main.lean": "e15e37b9aea663262166041a1c739a7d7794e691fe849d621690a0bdae735189",
        tri / "GaussianMinorants.lean": "37ffb2aae32f7eeb04831b60eb2f025d043e78a2e56218ca7c3950e573a81bb2",
    }
    for path, ref in files.items():
        assert sha256(path.read_bytes()).hexdigest() == ref, path
    print("pinned inputs: 5 SHA-256 matches")


def margins():
    # Unit area, b=sqrt(3)/2. Use pi<22/7 and e<11/4.
    b0, a1, r2, r3 = F(17, 20), F(11, 10), F(71, 100), F(58, 100)
    assert b0**2 < F(3, 4) and a1*a1*b0 > 1
    assert F(22, 7) < F(9, 5)**2 and 2*r2**2 > 1 and 3*r3**2 > 1
    assert 2*a1*F(9, 5)*(1+r2+r3) < 10 and F(11, 4)**11 < 10**5
    q, e = F(1, 10), F(1, 1000)
    assert (2*F(3, 2)+1)**2 <= 16 and F(3, 2)**2 > 2
    assert 16*(3-2*q)/(1-q)**2 <= 64 and q*(6+64*q*q) < 7
    assert 2*2*(3+1+7) == 44
    p = F(4, 100)+F(128, 10000)
    assert p < F(6, 100) and 2*p < 1 and 4*p < F(24, 100)
    assert F(24, 100)*e*100*F(11, 4) < 1
    l, u = 1-e, 1+e
    assert 5*u+F(24, 100)*e**2 < 6-e**2/100
    assert 7*l > 6+F(164, 10000)*e**2
    assert (1+2*u/l)**2 < 10 and b0 > F(3, 4)
    assert u**2 < 2*(b0-10*e)**2 and u*(F(1, 2)+4*e) < l
    assert (1+22*e)**2 < 2 and 2*e+e*e < 4*e
    co = (2*u*u-l*l)/(2*l*l)
    assert 0 < 2*l*l-u*u and 1-co*co > b0*b0
    assert max((2*u*u-l*l)/(2*l**3), u/l**2)/b0 < 2
    residues = {m*m+m*n+n*n for m, n in product(range(36), repeat=2)}
    assert {x % 36 for x in residues} == {0,1,3,4,7,9,12,13,16,19,21,25,27,28,31}
    assert [sum(m*m+m*n+n*n == k for m,n in product(range(-3,4),repeat=2))
            for k in range(1,4)] == [6,0,6]
    print("exact margins: scale, tail, shell, packing, facets, angle derivatives passed")
    print("squared lengths: all 1296 residue pairs and levels 1,2,3 passed")


b = sqrt(3)/2
a = 1/sqrt(b)
T = log(10**5)


def motif_check(name, dx, shear, points):
    # Columns (dx,0),(shear,n/dx), fractional coordinates in [0,1)^2.
    n = len(points)
    dy = n/dx
    norm = hypot(dx, shear, dy)
    tlist = (0.45, 2.2, 5.0, T+0.36, 2*(T+0.36), 3*(T+0.36))
    # Integer cutoff from lower bounds on the two smallest singular values.
    rd = 2 + ceil(sqrt(60/min(b*tlist[0], 0.85**2))*norm/n)
    rk = 1 + ceil(sqrt(60*max(b*tlist[-1], 2.4**2))*norm/pi)
    rows = []
    for x,y in points:
        rr = []
        for u,v in points:
            for m,j in product(range(-rd, rd+1), repeat=2):
                p,q = x-u+m, y-v+j
                if p or q:
                    rr.append(hypot(dx*p+shear*q,dy*q))
        rows.append(rr)
    modes = []
    for m,j in product(range(-rk, rk+1), repeat=2):
        if m or j:
            length = hypot(m/dx, j/dy-shear*m/n)
            values = [fsum(cos(2*pi*(m*(x-u)+j*(y-v))) for u,v in points) for x,y in points]
            modes.append((length,values))
    mismatch, tests = 0., 0
    for t in tlist:
        direct = [fsum(exp(-b*t*r*r) for r in row) for row in rows]
        for i in range(n):
            theta = pi/(b*t*n)*(n+fsum(exp(-(pi*k)**2/(b*t))*z[i] for k,z in modes))
            mismatch = max(mismatch, abs(theta-1-direct[i]))
        m = fsum(exp(-t*(j*j+j*k+k*k)) for j,k in product(range(-20,21),repeat=2) if j or k)
        diff = [v-m for v in direct]
        L = fsum(diff)
        assert L >= -2e-12
        for mask in range(1, 1 << n):
            indices = [i for i in range(n) if mask >> i & 1]
            xb = fsum(1+direct[i] for i in indices)
            assert abs(fsum(diff[i] for i in indices)) <= L+sqrt(max(0,L)*xb)+2e-12
            assert xb <= 2*(1+m)*len(indices)+3*L+2e-12
            tests += 1
    assert mismatch < 2e-12
    # Split the neutralized kernel at b*t=eta^2. Both self corrections matter.
    def split(eta):
        dr = fsum(erfc(eta*r)/r for row in rows for r in row)/(2*n)
        rec = fsum(fsum(z)*erfc(pi*k/eta)/k for k,z in modes)/(2*n*n)
        return dr+rec-eta/sqrt(pi)-sqrt(pi)/eta
    vals = [split(eta) for eta in (0.85, 2.4)]
    assert abs(vals[1]-vals[0]) < 3e-12
    print(f"{name:18s} N={n:2d} subsets={tests:5d} Poisson<2e-12 split<3e-12 w={vals[0]:.9f}")
    return vals[0]


if __name__ == "__main__":
    margins()
    one = [(0.,0.)]
    ref = motif_check("triangular", a, a/2, one)
    forms = [motif_check("thin self images", 0.23, 0.08, one),
             motif_check("square", 1., 0., one),
             motif_check("first shell tie", sqrt(2)*a, 0., one)]
    motif = [(0.91,0.04),(0.91,0.042),(0.02,0.8),(0.33,0.41),(0.58,0.9)]
    val = motif_check("skew cluster", 1.6, 0.69, motif)
    dup = motif_check("double period", 3.2, 0.69,
                      [((x+m)/2,y) for m in range(2) for x,y in motif])
    assert abs(val-dup) < 3e-12
    forms.append(val)
    assert min(forms) > ref
    print("all diagnostics passed, including preservation of w under period doubling")
