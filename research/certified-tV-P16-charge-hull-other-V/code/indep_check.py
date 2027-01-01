#!/usr/bin/env python3
"""Independent checker for tvcert outputs.

Rebuilds nothing from tvcert's block code except tvbasis (shared construction), but:
 1. checks every stored Rayleigh witness exactly (rational arithmetic) and that it is >= stored upper;
 2. re-proves each lower bound with exact Gaussian-integer Bareiss LDL (no floating point) on every
    momentum block, at the stored lower bound;
 3. redoes particle-hole shifts and the hull decisions from the stored intervals.
Usage: indep_check.py result.json
"""
import json, sys, time
from fractions import Fraction as F
from tvbasis import build_blocks, block_matrix
from bareiss import gpd_bareiss

def hull_check(bounds):
    Ns = sorted(bounds)
    out = {}
    for N in Ns:
        LN, UN = bounds[N]
        excl = None
        for A in [x for x in Ns if x < N]:
            for Bn in [x for x in Ns if x > N]:
                ch = (bounds[A][1] * (Bn - N) + bounds[Bn][1] * (N - A)) / (Bn - A)
                if ch < LN:
                    m = LN - ch
                    if excl is None or m > excl[0]:
                        excl = (m, A, Bn)
        left = max([(UN - bounds[A][0]) / (N - A) for A in Ns if A < N], default=None)
        right = min([(bounds[B][0] - UN) / (B - N) for B in Ns if B > N], default=None)
        ground = left is None or right is None or left < right
        out[N] = ('excluded', excl) if excl is not None and not ground else (('ground', None) if ground and excl is None else ('unresolved', None))
    return out

def main():
    d = json.load(open(sys.argv[1]))
    Vn, Vd = map(int, d['V'].split('/'))
    ok = True
    for Ns, w in sorted(d["witnesses"].items(), key=lambda kv: int(kv[0])):
        if len(sys.argv) > 2 and int(Ns) > int(sys.argv[2]):
            continue
        N = int(Ns)
        sec = d['sectors'][Ns]
        L_, U_ = F(sec['lower']), F(sec['upper'])
        blocks, B, _ = build_blocks(4, 4, N)
        k = tuple(w['k'])
        vecs = blocks[k]
        M, norms = block_matrix(vecs, B, 16, Vn, Vd)
        cr = [F(x) for x in w['c_re']]; ci = [F(x) for x in w['c_im']]
        n = len(M)
        num = F(0); den = F(0)
        for i in range(n):
            den += norms[i] * (cr[i] ** 2 + ci[i] ** 2)
            for j in range(n):
                m0, m1 = M[i][j]
                p0 = cr[i] * m0 + ci[i] * m1
                p1 = cr[i] * m1 - ci[i] * m0
                num += p0 * cr[j] - p1 * ci[j]
        R = num / den / Vd
        good_u = R <= U_ and R >= L_
        # exact lower bound: every block PD at L_
        t = time.time()
        allpd = True
        for kk, vv in blocks.items():
            if not vv:
                continue
            Mk, nk = (M, norms) if kk == k else block_matrix(vv, B, 16, Vn, Vd)
            m = len(Mk)
            a, b = L_.numerator, L_.denominator
            S = [[(b * Mk[i][j][0] - (a * Vd * nk[i] if i == j else 0), b * Mk[i][j][1]) for j in range(m)] for i in range(m)]
            if not gpd_bareiss(S):
                allpd = False
                print('  block not PD at lower bound', N, kk)
                break
        ok &= good_u and allpd
        print(f'N={N} rayleigh<=upper {R <= U_} rayleigh>=lower {R >= L_} exact_Bareiss_PD_at_lower {allpd} {time.time()-t:.1f}s', flush=True)
    bounds = {int(k): (F(v['lower']), F(v['upper'])) for k, v in d['sectors'].items()}
    for N in range(0, 8):
        Mn = 16 - N
        shift = F(Vn, Vd) * (32 - 4 * N)
        if bounds[Mn] != (bounds[N][0] + shift, bounds[N][1] + shift):
            ok = False; print('PH mismatch', Mn)
    hv = hull_check(bounds)
    for N in sorted(bounds):
        same = hv[N][0] == d['sectors'][str(N)]['verdict']
        ok &= same
        if not same:
            print('hull mismatch', N, hv[N], d['sectors'][str(N)]['verdict'])
    print('hull', [N for N in sorted(hv) if hv[N][0] == 'ground'])
    print('ALL OK' if ok else 'CHECK FAILED')

if __name__ == '__main__':
    main()
