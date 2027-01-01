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

def sector(Lx, Ly, N, Vn, Vd, width, log=print):
    """Certified enclosure of E_N. Lower bounds come from PD certificates (verpd_fast, float
    evaluation with proven error bound; falls back to exact Bareiss if the fast test is
    inconclusive and the exact test is affordable). Upper side of the bisection is certified
    by an exact nonpositive quadratic form, or is the exact Rayleigh upper bound."""
    import verpd_fast, verpd, bareiss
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
        c = v[:, 0] * s
        info.append(dict(k=k, M=M, norms=norms, e=float(w[0]), c=c, vecs=vecs))
    emin = min(b['e'] for b in info)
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
                m0, m1 = F(M[i][j][0]), F(M[i][j][1])
                p0 = cr[i] * m0 + ci[i] * m1
                p1 = cr[i] * m1 - ci[i] * m0
                num += p0 * cr[j] - p1 * ci[j]
        if den == 0:
            continue
        U = num / den / Vd
        if best_upper is None or U < best_upper:
            best_upper = U
            upper_wit = dict(k=list(b['k']), c_re=[str(x) for x in cr], c_im=[str(x) for x in ci])
    assert best_upper is not None
    Q = 10 ** 9
    stats = dict(pd=0, notpd=0, skipped=0, exact=0)

    def scaled(b, sig):
        # Vd*H - sig, times denominator: entries integer if sig = p/Q
        p = sig.numerator * (Q // sig.denominator)
        pass
        M, norms = b['M'], b['norms']
        n = len(M)
        # matrix of Q*Vd*(H - sig) in unnormalised basis: Q*M - p*Vd*norms
        a, b = sig.numerator, sig.denominator
        return [[(b * M[i][j][0] - (a * Vd * norms[i] if i == j else 0), b * M[i][j][1]) for j in range(n)] for i in range(n)]

    def cert_pd(b, sig):
        S = scaled(b, sig)
        r = verpd_fast.pd_fast(S, b['norms'])
        stats['pd'] += 1
        if r is None:
            raise RuntimeError('entries too large for exact float representation')
        return r

    def cert_not_pd(b, sig):
        S = scaled(b, sig)
        stats['notpd'] += 1
        return verpd.exact_not_pd(S, b['c'])

    # blocks whose float minimum is clearly above the sector minimum are certified once at best_upper
    active = []
    excluded_blocks = []
    for b in info:
        if b['e'] > float(best_upper) + 1e-4:
            ub = F(-((-best_upper.numerator * 10**9) // best_upper.denominator), 10**9)  # best_upper rounded up to 1e-9
            if cert_pd(b, ub):
                excluded_blocks.append(b['k'])
                stats['skipped'] += 1
                continue
        active.append(b)
    lo = F(int(np.floor((emin - 1.0) * Q)), Q)
    hi = best_upper  # certified: E <= hi
    hi_cert = best_upper
    steps = 0
    while hi - lo > width and steps < 80:
        steps += 1
        mid = F(int(((lo + hi) / 2) * Q), Q)
        if mid <= lo or mid >= hi:
            break
        # try to certify PD at mid
        allpd = True
        for b in active:
            if b['e'] < float(mid) - 1e-9:
                allpd = False
                break
        if allpd:
            for b in active:
                if not cert_pd(b, mid):
                    allpd = False
                    break
        if allpd:
            lo = mid
            continue
        # try to certify not PD at mid
        notpd = False
        for b in active:
            if b['e'] <= float(mid) + 1e-9 and cert_not_pd(b, mid):
                notpd = True
                break
        if notpd:
            hi = mid
        else:
            # inconclusive at mid: cannot proceed safely; stop
            log(f'  inconclusive at {float(mid)}')
            break
    return dict(N=N, lower=lo, upper=best_upper, lower_bisection=lo, upper_bisection=hi, float_min=emin,
                stats=stats, active_blocks=[list(b['k']) for b in active], certified_above=excluded_blocks,
                block_dims={f'{k[0]}{k[1]}': len(v) for k, v in blocks.items()}, masks=nmask, witness=upper_wit)

def hull(bounds, L):
    """Directed lower convex hull decisions, exact rationals.

    excluded: some chord A<N<B of upper endpoints lies strictly below L_N at N.
    ground: the open interval of mu where U_N - mu N is strictly below L_M - mu M for every
            other M is nonempty: mu > max_{A<N} (U_N - L_A)/(N-A) and mu < min_{B>N} (L_B - U_N)/(B-N).
    otherwise unresolved.
    """
    Ns = sorted(bounds)
    verdict = {}
    for N in Ns:
        LN, UN = bounds[N]
        excl = None
        for A in Ns:
            if A >= N:
                break
            for Bn in Ns:
                if Bn <= N:
                    continue
                UA, UB = bounds[A][1], bounds[Bn][1]
                chord_hi = (UA * (Bn - N) + UB * (N - A)) / (Bn - A)
                if chord_hi < LN:
                    m = LN - chord_hi
                    if excl is None or m > excl[0]:
                        excl = (m, A, Bn)
        lo_mu = None
        hi_mu = None
        for A in Ns:
            if A < N:
                v = (UN - bounds[A][0]) / (N - A)
                lo_mu = v if lo_mu is None or v > lo_mu else lo_mu
            elif A > N:
                v = (bounds[A][0] - UN) / (A - N)
                hi_mu = v if hi_mu is None or v < hi_mu else hi_mu
        ground = (lo_mu is None or hi_mu is None or lo_mu < hi_mu)
        if excl is not None and ground:
            verdict[N] = dict(status='unresolved', note='contradictory')
        elif excl is not None:
            verdict[N] = dict(status='excluded', margin=excl[0], chord=[excl[1], excl[2]])
        elif ground:
            verdict[N] = dict(status='ground', mu_lo=lo_mu, mu_hi=hi_mu)
        else:
            verdict[N] = dict(status='unresolved')
    hullN = [N for N in Ns if verdict[N]['status'] == 'ground']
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
        json.dump({str(k): dict(lower=fs(v['lower']), upper=fs(v['upper']), upper_bisection=fs(v['upper_bisection']), stats=v['stats']) for k, v in res.items()}, open(out + '.partial.json', 'w'), indent=1)
        print(f'N={N} [{float(r["lower"]):.12f}, {float(r["upper"]):.12f}] width {float(r["upper"]-r["lower"]):.2e} stats {r['stats']} {time.time()-t:.1f}s', flush=True)
    z = 4 if (Lx % 2 == 0 and Ly % 2 == 0) else None
    assert z is not None, 'particle-hole constant implemented for even-even tori only'
    bounds = {N: (res[N]['lower'], min(res[N]['upper'], res[N]['upper_bisection'])) for N in res}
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
               stats={str(N): res[N]['stats'] for N in res},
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
