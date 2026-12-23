#!/usr/bin/env python3
"""O-28: can ideal structure factor / exchange derive g0(N), beta(N)?

Archived data (rs=22, A = amplitude-doubling saving, microHa/e):
  N=26: 13+13 A=-24.52+-2.58; 21+5 A=-20.37+-2.70; 25+1 A=-3.63+-3.39
        (SPIN.md at c3c097e)
  N=50: 25+25 A=-35.01+-2.78; 29+21 A=-33.24+-4.09;
        37+13 A=-21.12+-3.54; 45+5 A=-8.51+-4.25
        (SPIN.md; spin-zeta4/results.md; spin-g-saturating/results.md)
dA(zeta) = A(zeta)-A(0), g = dA/zeta^2.  Saturating form g=g0/(1+beta zeta^2).

Candidate derived shapes for dA (one free overall scale K per N, no shape fit):
  z2        same-spin pair fraction change, exactly zeta^2 (beta=0)
  exch      2D exchange shape [(1+z)^1.5+(1-z)^1.5]/2-1  (beta<0)
  sat1.5    fitted N=50 form zeta^2/(1+1.5 zeta^2)       (beta=+1.5, control)
  idealTcont  eight-shell RPA coefficient mismatch sum_q m_q [T_q(z)-T_q(0)],
            T_q = .5[1/S0 - sqrt(1/S0^2+8 rs/q^3)] (checkpoint units, N*T_k),
            S0 = continuum ideal charge structure factor, q=sqrt(4 pi n/N),
            shells n=1,2,4,5,8,9,10,13 (SHELL.md)
  idealTexact same with exact finite-occupation S0(k)=1-overlap/N on the
            square reciprocal lattice (closed shells only)

Run: python3 spin_response_shapes.py   (numpy only, <1 s)
"""
import math
import numpy as np

RS = 22.0
SHELLS = [1, 2, 4, 5, 8, 9, 10, 13]
DATA = {  # N: (A0, se0, [(Nup, Ndn, A, se), ...])
    26: (-24.52, 2.58, [(21, 5, -20.37, 2.70), (25, 1, -3.63, 3.39)]),
    50: (-35.01, 2.78, [(29, 21, -33.24, 4.09), (37, 13, -21.12, 3.54),
                        (45, 5, -8.51, 4.25)]),
}

_pts = sorted([(x, y) for x in range(-8, 9) for y in range(-8, 9)],
              key=lambda p: p[0] ** 2 + p[1] ** 2)


def occ(n):
    """Closed-shell occupied set on square reciprocal lattice."""
    s, i = set(), 0
    while len(s) < n:
        r = _pts[i][0] ** 2 + _pts[i][1] ** 2
        shell = [p for p in _pts if p[0] ** 2 + p[1] ** 2 == r]
        s.update(shell)
        i += len(shell)
    assert len(s) == n, (n, len(s))
    return s


def reps(n):
    v = [(x, y) for x in range(-4, 5) for y in range(-4, 5) if x * x + y * y == n]
    out = []
    for p in v:
        if (-p[0], -p[1]) not in out:
            out.append(p)
    return out


def s0_exact(nup, ndn):
    n = nup + ndn
    ou, od = occ(nup), occ(ndn)
    out = []
    for sh in SHELLS:
        vals = []
        for k in reps(sh):
            ov = (sum(1 for p in ou if (p[0] + k[0], p[1] + k[1]) in ou)
                  + sum(1 for p in od if (p[0] + k[0], p[1] + k[1]) in od))
            vals.append(1 - ov / n)
        out.append((sh, len(reps(sh)), float(np.mean(vals))))
    return out


def s0_cont(nup, ndn):
    n = nup + ndn
    z = (nup - ndn) / n
    out = []
    for sh in SHELLS:
        q = math.sqrt(4 * math.pi * sh / n)  # q = k r_s
        s = 0.0
        for sgn in (+1, -1):
            w = (1 + sgn * z) / 2
            if w == 0:
                continue
            x = q / (2 * math.sqrt(2 * (1 + sgn * z)))  # q/(2 kF_sigma r_s)
            f = 1.0 if x >= 1 else 2 / math.pi * (math.asin(x) + x * math.sqrt(1 - x * x))
            s += w * f
        out.append((sh, len(reps(sh)), s))
    return out


def ideal_t(nup, ndn, exact):
    """sum_q m_q [T_q(zeta)-T_q(0)] in checkpoint units."""
    n = nup + ndn
    get = s0_exact if exact else s0_cont
    bal = get(n // 2, n - n // 2)
    cur = get(nup, ndn)
    tot = 0.0
    for (sh, m, sv), (_, _, bv) in zip(cur, bal):
        q = math.sqrt(4 * math.pi * sh / n)
        t = lambda s: 0.5 * (1 / s - math.sqrt(1 / s ** 2 + 8 * RS / q ** 3))
        tot += m * (t(sv) - t(bv))
    return tot


def shape(name, nup, ndn):
    n = nup + ndn
    z = (nup - ndn) / n
    if name == "z2":
        return z * z
    if name == "sat1.5":
        return z * z / (1 + 1.5 * z * z)
    if name == "exch":
        return ((1 + z) ** 1.5 + (1 - z) ** 1.5) / 2 - 1
    if name == "idealTcont":
        return ideal_t(nup, ndn, exact=False)
    if name == "idealTexact":
        return ideal_t(nup, ndn, exact=True)
    raise ValueError(name)


def main():
    rng = np.random.default_rng(1)
    for n, (a0, se0, rows) in DATA.items():
        print(f"\nN={n} rs={RS:g}  A(0)={a0}+-{se0}")
        for nup, ndn, a, se in rows:
            z = (nup - ndn) / n
            print(f"  {nup}+{ndn} zeta={z:.3f} dA={a-a0:+.2f} g={(a-a0)/z**2:.1f}")
        for name in ["z2", "sat1.5", "exch", "idealTcont", "idealTexact"]:
            x = np.array([shape(name, u, d) for u, d, _, _ in rows])
            y = np.array([a - a0 for _, _, a, _ in rows])
            se = np.array([math.hypot(s, se0) for _, _, _, s in rows])
            k = np.sum(x * y / se ** 2) / np.sum(x * x / se ** 2)
            chi2 = np.sum(((y - k * x) / se) ** 2)
            print(f"  {name:11s} K={k:8.3f} chi2={chi2:5.2f} dof={len(rows)-1} "
                  f"pred={np.round(k * x, 2)}")
        # beta from the two largest-zeta points, MC error propagation
        (u1, d1, a1, s1), (u2, d2, a2, s2) = rows[-2], rows[-1]
        z1, z2 = (u1 - d1) / n, (u2 - d2) / n
        base = rng.normal(a0, se0, 200000)
        g1 = (rng.normal(a1, s1, 200000) - base) / z1 ** 2
        g2 = (rng.normal(a2, s2, 200000) - base) / z2 ** 2
        r = g2 / g1
        beta = (1 - r) / (r * z2 ** 2 - z1 ** 2)
        print(f"  beta(pair) median={np.median(beta):+.2f} "
              f"16/84%=[{np.percentile(beta,16):+.2f},{np.percentile(beta,84):+.2f}]")
    # effective beta of derived shapes from g(z2)/g(z1) at N=50 points
    print("\nderived-shape g ratios (N=50, zeta .48->.80; >1 means beta<0):")
    for name in ["z2", "exch", "idealTcont", "idealTexact"]:
        g1 = shape(name, 37, 13) / 0.48 ** 2
        g2 = shape(name, 45, 5) / 0.80 ** 2
        beta = (1 - g2 / g1) / ((g2 / g1) * 0.64 - 0.2304)
        print(f"  {name:11s} g(.80)/g(.48)={g2/g1:.3f} beta_eff={beta:+.2f}")
    print("\nlocked-shape predictions, N=50 49+1 (zeta=.96), dA anchored at 45+5 dA=26.50:")
    for name in ["sat1.5", "z2", "exch", "idealTcont", "idealTexact"]:
        print(f"  {name:11s} dA={26.50 * shape(name,49,1)/shape(name,45,5):.1f}")
    print("\nSE on g(.48)-g(.80) at N=50 vs per-ensemble SE(A) s:")
    for s in [4, 2, 1, 0.7]:
        z1, z2 = 0.48, 0.80
        print(f"  s={s}: {s*math.sqrt(1/z1**4+1/z2**4+(1/z1**2-1/z2**2)**2):.1f}")


if __name__ == "__main__":
    main()
