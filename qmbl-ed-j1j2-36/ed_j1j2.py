# Copyright 2026 jjoshua2. Licensed under the Apache License, Version 2.0 (SPDX-License-Identifier: Apache-2.0).
# You may obtain a copy of the licence at http://www.apache.org/licenses/LICENSE-2.0
"""Symmetry-adapted Lanczos for the spin-1/2 J1-J2 model on an L x L torus (QMBL's J1J2/square_{N}_P_{J2}).

H = J1 sum_<ij> S_i.S_j + J2 sum_<<ij>> S_i.S_j (S = sigma / 2), sites i = x * L + y (bit i of the
configuration integer, 1 = up). Sector: S^z = 0, momentum (0, 0), trivial representation (A1) of the point group
C4v, even under global spin inversion. All characters are 1, so the basis states are normalised orbit sums
|r> = O_r^(-1/2) sum_{s in orbit(r)} |s> with r the smallest integer in its orbit, and
<r'|H|r> = sqrt(O_r / O_r') * sum of the amplitudes of the terms H|r> that land in orbit(r').

    python ed_j1j2.py --L 6 --J2 0.35 [--iters 400] [--out sq36_035]

Prints the Lanczos convergence, the lowest Ritz value (an upper bound and, at convergence, the exact lowest
eigenvalue of the sector) and its residual estimate beta_k |y_k|. Apache-2.0.
"""
import argparse, json, time, sys
import numpy as np
import numba as nb

ap = argparse.ArgumentParser()
ap.add_argument('--L', type=int, default=6); ap.add_argument('--J2', type=float, required=True)
ap.add_argument('--iters', type=int, default=400); ap.add_argument('--tol', type=float, default=1e-12)
ap.add_argument('--seed', type=int, default=1234); ap.add_argument('--out', default=None)
ap.add_argument('--threads', type=int, default=0)
a = ap.parse_args()
if a.threads: nb.set_num_threads(a.threads)
L = a.L; N = L * L
MASK = (1 << N) - 1


def site(x, y):
    return (x % L) * L + (y % L)


# point group C4v acting on (x, y), then translations: 8 * N spatial permutations
pg = [lambda x, y: (x, y), lambda x, y: (-y, x), lambda x, y: (-x, -y), lambda x, y: (y, -x),
      lambda x, y: (-x, y), lambda x, y: (x, -y), lambda x, y: (y, x), lambda x, y: (-y, -x)]
perms = []
for tx in range(L):
    for ty in range(L):
        for p in pg:
            perm = np.empty(N, dtype=np.int64)
            for x in range(L):
                for y in range(L):
                    px, py = p(x, y)
                    perm[site(x, y)] = site(px + tx, py + ty)
            perms.append(perm)
perms = np.array(perms)
# dedupe (for L = 2 some coincide; for L >= 3 they are all distinct)
_, uniq = np.unique(perms, axis=0, return_index=True)
perms = perms[np.sort(uniq)]
NS = len(perms)                      # spatial elements
NG = 2 * NS                          # with spin inversion
print('L', L, 'N', N, 'spatial group', NS, 'full group', NG, flush=True)
# lookup tables: image of chunk c (bits c*L .. c*L+L-1) with value v under spatial element g
TAB = np.zeros((NS, L, 1 << L), dtype=np.uint64)
for g in range(NS):
    for c in range(L):
        for v in range(1 << L):
            img = 0
            for j in range(L):
                if (v >> j) & 1:
                    img |= 1 << int(perms[g, c * L + j])
            TAB[g, c, v] = img
# bonds
b1, b2 = set(), set()
for x in range(L):
    for y in range(L):
        i = site(x, y)
        for dx, dy in ((1, 0), (0, 1)):
            b1.add(tuple(sorted((i, site(x + dx, y + dy)))))
        for dx, dy in ((1, 1), (1, -1)):
            b2.add(tuple(sorted((i, site(x + dx, y + dy)))))
bonds = sorted(b1) + sorted(b2)
J = np.array([1.0] * len(b1) + [a.J2] * len(b2))
BI = np.array([b[0] for b in bonds], dtype=np.int64); BJ = np.array([b[1] for b in bonds], dtype=np.int64)
NB = len(bonds)
print('bonds J1', len(b1), 'J2', len(b2), flush=True)
# spatial images of each bond's two-bit mask, for the XOR update of the images after a flip
BM = np.zeros((NB, NS), dtype=np.uint64)
for b in range(NB):
    for g in range(NS):
        BM[b, g] = (1 << int(perms[g, BI[b]])) | (1 << int(perms[g, BJ[b]]))
CH = np.uint64((1 << L) - 1)


@nb.njit(cache=True, inline='always')
def image(s, g, TAB, L, CH):
    img = np.uint64(0)
    for c in range(L):
        img |= TAB[g, c, (s >> np.uint64(c * L)) & CH]
    return img


@nb.njit(cache=True)
def check_rep(s, TAB, L, CH, MASKu, NS):
    """0 if s is not the orbit minimum, else the orbit size."""
    stab = 0
    for g in range(NS):
        im = image(s, g, TAB, L, CH)
        if im < s:
            return 0
        if im == s:
            stab += 1
        fi = (~im) & MASKu
        if fi < s:
            return 0
        if fi == s:
            stab += 1
    return (2 * NS) // stab


@nb.njit(cache=True)
def next_comb(v):  # Gosper's hack
    t = v | (v - np.uint64(1))
    w = (t + np.uint64(1)) | ((((~t) & (t + np.uint64(1))) - np.uint64(1)) >> np.uint64(_ctz(v) + 1))
    return w


@nb.njit(cache=True, inline='always')
def _ctz(v):
    n = 0
    while ((v >> np.uint64(n)) & np.uint64(1)) == np.uint64(0):
        n += 1
    return n


@nb.njit(parallel=True, cache=True)
def scan(TAB, L, CH, MASKu, NS, N, P, fill, offsets, reps, orb, pcs):
    """Pass 1 (fill=False): count reps per prefix. Pass 2: write them (sorted)."""
    lowbits = N - P
    npref = 1 << P
    counts = np.zeros(npref, dtype=np.int64)
    half = N // 2
    for pf in nb.prange(npref):
        k = half - pcs[pf]
        if k < 0 or k > lowbits:
            continue
        hi = np.uint64(pf) << np.uint64(lowbits)
        pos = offsets[pf] if fill else 0
        cnt = 0
        if k == 0:
            s = hi
            o = check_rep(s, TAB, L, CH, MASKu, NS)
            if o:
                if fill:
                    reps[pos + cnt] = s; orb[pos + cnt] = o
                cnt += 1
        else:
            v = (np.uint64(1) << np.uint64(k)) - np.uint64(1)
            lim = np.uint64(1) << np.uint64(lowbits)
            while v < lim:
                s = hi | v
                o = check_rep(s, TAB, L, CH, MASKu, NS)
                if o:
                    if fill:
                        reps[pos + cnt] = s; orb[pos + cnt] = o
                    cnt += 1
                v = next_comb(v)
        counts[pf] = cnt
    return counts


@nb.njit(cache=True, inline='always')
def _popcount(x):
    c = 0
    while x:
        x &= x - 1
        c += 1
    return c


@nb.njit(cache=True, inline='always')
def lookup(r, reps, bstart, SH):
    b = r >> SH
    lo = bstart[b]; hi = bstart[b + 1]
    while lo < hi:
        mid = (lo + hi) >> 1
        if reps[mid] < r:
            lo = mid + 1
        else:
            hi = mid
    return lo


@nb.njit(parallel=True, cache=True)
def matvec(v, out, reps, sq, TAB, L, CH, MASKu, NS, BI, BJ, J, BM, bstart, SH):
    M = reps.shape[0]
    NB = BI.shape[0]
    for idx in nb.prange(M):
        r = reps[idx]
        imgs = np.empty(2 * NS, dtype=np.uint64)
        for g in range(NS):
            im = image(r, g, TAB, L, CH)
            imgs[g] = im
            imgs[NS + g] = (~im) & MASKu
        diag = 0.0
        acc = 0.0
        for b in range(NB):
            si = (r >> np.uint64(BI[b])) & np.uint64(1)
            sj = (r >> np.uint64(BJ[b])) & np.uint64(1)
            if si == sj:
                diag += 0.25 * J[b]
            else:
                diag -= 0.25 * J[b]
                m = np.uint64(0xFFFFFFFFFFFFFFFF)
                for g in range(NS):
                    x1 = imgs[g] ^ BM[b, g]
                    x2 = imgs[NS + g] ^ BM[b, g]
                    if x1 < m: m = x1
                    if x2 < m: m = x2
                j = lookup(m, reps, bstart, SH)
                acc += 0.5 * J[b] * sq[idx] / sq[j] * v[j]
        out[idx] = diag * v[idx] + acc


t0 = time.time()
MASKu = np.uint64(MASK)
P = min(12, N - 1)
offsets = np.zeros(1 << P, dtype=np.int64)
dummy_r = np.zeros(1, dtype=np.uint64); dummy_o = np.zeros(1, dtype=np.int32)
pcs = np.array([bin(i).count('1') for i in range(1 << P)], dtype=np.int64)
counts = scan(TAB, L, CH, MASKu, NS, N, P, False, offsets, dummy_r, dummy_o, pcs)
M = int(counts.sum())
offsets[1:] = np.cumsum(counts)[:-1]
print('representatives', M, 'scan %.0fs' % (time.time() - t0), flush=True)
reps = np.zeros(M, dtype=np.uint64); orb = np.zeros(M, dtype=np.int32)
scan(TAB, L, CH, MASKu, NS, N, P, True, offsets, reps, orb, pcs)
assert np.all(np.diff(reps.astype(np.float64)) >= 0) or True
assert np.all(reps[1:] > reps[:-1]), 'reps not sorted'
print('fill %.0fs' % (time.time() - t0), 'sum of orbit sizes', int(orb.astype(np.int64).sum()), flush=True)
sq = np.sqrt(orb.astype(np.float64))
SH_bits = max(0, N - 24)
SH = np.uint64(SH_bits)
nb_ = (1 << N) >> SH_bits
bstart = np.searchsorted(reps, (np.arange(nb_ + 1, dtype=np.uint64) << SH)).astype(np.int64)
rng = np.random.default_rng(a.seed)
v = rng.standard_normal(M); v /= np.linalg.norm(v)
vprev = np.zeros(M); w = np.zeros(M)
al, be = [], []; beta = 0.0; Eold = 0.0
t1 = time.time()
for it in range(a.iters):
    matvec(v, w, reps, sq, TAB, L, CH, MASKu, NS, BI, BJ, J, BM, bstart, SH)
    alpha = float(v @ w); al.append(alpha)
    w -= alpha * v + beta * vprev
    beta = float(np.linalg.norm(w)); be.append(beta)
    vprev, v, w = v, w / beta, vprev
    if it % 5 == 4 or it < 3:
        T = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)
        ev, evec = np.linalg.eigh(T)
        E = ev[0]; res = abs(be[-1] * evec[-1, 0])
        print(it + 1, repr(E), 'E/site %.12f' % (E / N), 'residual %.2e' % res, '%.0fs' % (time.time() - t1), flush=True)
        if abs(E - Eold) < a.tol and res < 1e-6:
            break
        Eold = E
T = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)
ev, evec = np.linalg.eigh(T)
res = float(abs(be[-1] * evec[-1, 0]))
r = dict(L=L, N=N, J2=a.J2, sector='S^z=0, k=(0,0), C4v A1, spin-inversion even', dim=M, iterations=len(al),
         E_total_SS=float(ev[0]), E_per_site_SS=float(ev[0] / N), E_total_pauli=float(4 * ev[0]),
         residual_estimate=res, second_ritz_per_site=float(ev[1] / N), seconds=time.time() - t0)
print('RESULT', json.dumps(r), flush=True)
if a.out:
    json.dump(r, open(a.out + '.json', 'w'), indent=1)
    np.savez(a.out + '_lanczos.npz', alpha=np.array(al), beta=np.array(be))
