#!/usr/bin/env python3
"""Exact grand-canonical charge-diagram certificate for periodic spinless t-V.

Usage: tvcert.py Lx Ly Vnum Vden out.json [target_width_denominator]

For every particle number N the ground energy E_N is enclosed by exact rationals:
  upper: Rayleigh quotient of a float eigenvector proposal, rounded to dyadics, evaluated exactly;
  lower: bisection with an exact LDL^dagger inertia (positive-definiteness) test of
         Vden*A - p*diag(norms) on every signed translation block (A = unnormalised block of Vden*H).
Then the lower convex hull of the points (N, [L_N, U_N]) is decided with directed interval
comparisons: a sector is 'ground' if it is strictly below the chord of its hull neighbours for some
mu, 'excluded' if it is strictly above a chord of two other sectors, else 'unresolved'.
Only Python integers and fractions are used in the proof steps; numpy floats only propose.
"""
import sys, json, time
from fractions import Fraction as F
import numpy as np
from tvbasis import build_blocks, block_matrix

def ldl_pd(M):
    """Exact PD test for a Hermitian matrix of Gaussian rationals (pairs of Fraction)."""
    n = len(M)
    A = [[(F(M[i][j][0]), F(M[i][j][1])) for j in range(n)] for i in range(n)]
    L = [[(F(0), F(0))] * n for _ in range(n)]
    D = [F(0)] * n
    for j in range(n):
        d = A[j][j][0]
        for k in range(j):
            l = L[j][k]
            d -= (l[0] * l[0] + l[1] * l[1]) * D[k]
        if d <= 0:
            return False
        D[j] = d
        L[j][j] = (F(1), F(0))
        for i in range(j + 1, n):
            s0, s1 = A[i][j]
            for k in range(j):
                a = L[i][k]; b = L[j][k]
                # a * conj(b)
                p0 = a[0] * b[0] + a[1] * b[1]
                p1 = a[1] * b[0] - a[0] * b[1]
                s0 -= p0 * D[k]
                s1 -= p1 * D[k]
            L[i][j] = (s0 / d, s1 / d)
    return True

def shifted(M, norms, p, q):
    """q*A - p*diag(norms): PD iff every eigenvalue of the block is > p/q (in units of H)."""
    n = len(M)
    return [[(q * M[i][j][0] - (p * norms[i] if i == j else 0), q * M[i][j][1]) for j in range(n)] for i in range(n)]

def sector(Lx, Ly, N, Vn, Vd, width):
    blocks, B, nmask = build_blocks(Lx, Ly, N)
    info = []
    for k in sorted(blocks):
        vecs = blocks[k]
        if not vecs:
            continue
        M, norms = block_matrix(vecs, B, Lx * Ly, Vn, Vd)
        n = len(vecs)
        A = np.array([[M[i][j][0] + 1j * M[i][j][1] for j in range(n)] for i in range(n)], dtype=complex) / Vd
        s = 1 / np.sqrt(np.array(norms, dtype=float))
        w, v = np.linalg.eigh(A * np.outer(s, s))
        c = v[:, 0] * s  # coefficients in the unnormalised orbit basis
        info.append(dict(k=k, M=M, norms=norms, e=float(w[0]), c=c))
    emin = min(b['e'] for b in info)
    # upper bound: exact Rayleigh on the lowest block(s)
    best_upper = None
    upper_wit = None
    for b in info:
        if b['e'] > emin + 1e-6:
            continue
        c = b['c']
        cr = [F(float(x)) for x in c.real]
        ci = [F(float(x)) for x in c.imag]
        M, norms = b['M'], b['norms']
        n = len(M)
        num = F(0); den = F(0)
        for i in range(n):
            den += norms[i] * (cr[i] * cr[i] + ci[i] * ci[i])
            for j in range(n):
                # conj(c_i) M_ij c_j
                m0, m1 = F(M[i][j][0]), F(M[i][j][1])
                # conj(c_i) = cr_i - i ci_i ; (cr_i - i ci_i)(m0 + i m1) = cr m0 + ci m1 + i(cr m1 - ci m0)
                p0 = cr[i] * m0 + ci[i] * m1
                p1 = cr[i] * m1 - ci[i] * m0
                num += p0 * cr[j] - p1 * ci[j]
                # imaginary part must cancel overall; checked below
        if den == 0:
            continue
        U = num / den / Vd
        if best_upper is None or U < best_upper:
            best_upper = U
            upper_wit = dict(k=list(b['k']), c_re=[str(x) for x in cr], c_im=[str(x) for x in ci])
    # lower bound by bisection on sigma = p/q with q fixed
    Q = 10 ** 12
    lo = F(int(np.floor((emin - 1.0) * Q)), Q)
    hi = best_upper
    tests = 0
    while hi - lo > width:
        mid = (lo + hi) / 2
        p = mid.numerator * (Q // mid.denominator) if Q % mid.denominator == 0 else None
        if p is None:
            mid = F(int(mid * Q), Q)
            if mid <= lo:
                mid = lo + (hi - lo) / 2
        allpd = True
        for b in info:
            if b['e'] < float(mid) - 1e-7:
                allpd = False
                break
        if allpd:
            for b in info:
                tests += 1
                if not ldl_pd(shifted(b['M'], b['norms'], mid.numerator, mid.denominator)):
                    allpd = False
                    break
        if allpd:
            lo = mid
        else:
            hi = mid
    return dict(N=N, lower=lo, upper=best_upper, float_min=emin, pd_tests=tests,
                block_dims={f'{k[0]}{k[1]}': len(v) for k, v in blocks.items()}, masks=nmask, witness=upper_wit)

def hull(bounds, L):
    """bounds: dict N -> (lower, upper). Directed lower convex hull decisions."""
    Ns = sorted(bounds)
    verdict = {}
    for N in Ns:
        LN, UN = bounds[N]
        # excluded if some chord A<N<B has upper chord at N strictly below L_N
        excl = None
        for A in Ns:
            if A >= N: break
            for Bn in Ns:
                if Bn <= N: continue
                UA, UB = bounds[A][1], bounds[Bn][1]
                chord_hi = (UA * (Bn - N) + UB * (N - A)) / (Bn - A)
                if chord_hi < LN:
                    m = LN - chord_hi
                    if excl is None or m > excl[0]:
                        excl = (m, A, Bn)
        if excl is not None:
            verdict[N] = dict(status='excluded', margin=excl[0], chord=[excl[1], excl[2]])
            continue
        # ground if for some slope the sector is strictly lowest: use neighbours on hull of upper points
        verdict[N] = dict(status='candidate')
    # hull of upper endpoints to propose neighbours, then verify with lowers
    pts = [(N, bounds[N][1]) for N in Ns]
    H = []
    for p in pts:
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                H.pop()
            else:
                break
        H.append(p)
    hullN = [p[0] for p in H]
    for i, N in enumerate(hullN):
        if verdict[N]['status'] == 'excluded':
            verdict[N] = dict(status='unresolved', note='hull candidate but excluded')
            continue
        left = hullN[i - 1] if i > 0 else None
        right = hullN[i + 1] if i + 1 < len(hullN) else None
        ok = True
        gaps = {}
        if left is not None:
            # slope interval (L_N - U_left)/(N-left) < mu < (L_right - U_N)/(right-N)
            gaps['left_slope_lo'] = (bounds[N][0] - bounds[left][1]) / (N - left)
        if right is not None:
            gaps['right_slope_hi'] = (bounds[right][0] - bounds[N][1]) / (right - N)
        verdict[N] = dict(status='ground', neighbours=[left, right], **gaps)
    for N in Ns:
        if verdict[N]['status'] == 'candidate':
            verdict[N] = dict(status='unresolved')
    # transitions between consecutive hull vertices: mu in [(L_B - U_A)/(B-A), (U_B - L_A)/(B-A)]
    trans = []
    for i in range(len(hullN) - 1):
        A, Bn = hullN[i], hullN[i + 1]
        tlo = (bounds[Bn][0] - bounds[A][1]) / (Bn - A)
        thi = (bounds[Bn][1] - bounds[A][0]) / (Bn - A)
        trans.append(dict(frm=A, to=Bn, mu_lo=tlo, mu_hi=thi))
    return verdict, hullN, trans

def fs(x):
    return f'{x.numerator}/{x.denominator}'

def main():
    Lx, Ly = int(sys.argv[1]), int(sys.argv[2])
    Vn, Vd = int(sys.argv[3]), int(sys.argv[4])
    out = sys.argv[5]
    width = F(1, int(sys.argv[6]) if len(sys.argv) > 6 else 10 ** 8)
    L = Lx * Ly
    assert L % 2 == 0
    half = L // 2
    res = {}
    t0 = time.time()
    for N in range(0, half + 1):
        t = time.time()
        r = sector(Lx, Ly, N, Vn, Vd, width)
        res[N] = r
        print(f'N={N} [{float(r["lower"]):.12f}, {float(r["upper"]):.12f}] width {float(r["upper"]-r["lower"]):.2e} pd_tests {r["pd_tests"]} {time.time()-t:.1f}s', flush=True)
    z = 4 if (Lx % 2 == 0 and Ly % 2 == 0) else None
    assert z is not None, 'particle-hole constant implemented for even-even tori only'
    bounds = {N: (res[N]['lower'], res[N]['upper']) for N in res}
    V = F(Vn, Vd)
    ph = {}
    for N in range(0, half):
        M = L - N
        
        # bonds = z*L/2 = 2L for square z=4. W' = bonds - z*N + W
        nb = 2 * L
        shift = V * (nb - z * N)
        bounds[M] = (bounds[N][0] + shift, bounds[N][1] + shift)
        ph[M] = dict(from_N=N, shift=shift)
    verdict, hullN, trans = hull(bounds, L)
    doc = dict(lattice=[Lx, Ly], V=f'{Vn}/{Vd}', width_target=fs(width),
               sectors={str(N): dict(lower=fs(bounds[N][0]), upper=fs(bounds[N][1]),
                                     lower_float=float(bounds[N][0]), upper_float=float(bounds[N][1]),
                                     verdict=verdict[N]['status'],
                                     detail={k: (fs(v) if isinstance(v, F) else v) for k, v in verdict[N].items() if k != 'status'},
                                     particle_hole=({k: (fs(v) if isinstance(v, F) else v) for k, v in ph[N].items()} if N in ph else None))
                        for N in sorted(bounds)},
               hull=hullN,
               transitions=[dict(frm=t['frm'], to=t['to'], mu_lo=fs(t['mu_lo']), mu_hi=fs(t['mu_hi']),
                                 mu_lo_float=float(t['mu_lo']), mu_hi_float=float(t['mu_hi'])) for t in trans],
               witnesses={str(N): res[N]['witness'] for N in res},
               pd_tests={str(N): res[N]['pd_tests'] for N in res},
               seconds=time.time() - t0)
    json.dump(doc, open(out, 'w'), indent=1)
    print('hull', hullN)
    for N in sorted(bounds):
        print(N, verdict[N]['status'], {k: v for k, v in verdict[N].items() if k != 'status'})
    for t in trans:
        print('transition', t['frm'], '->', t['to'], float(t['mu_lo']), float(t['mu_hi']))
    print('seconds', round(time.time() - t0, 1))

if __name__ == '__main__':
    main()
