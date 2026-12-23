"""Stripe Slater-Jastrow-doublon-holon state of PR #138, with a Metropolis-friendly evaluation.

Same wave function and same state.npz as ../host_state.py; only the cost differs. The verifier's sampler asks
for one proposal per chain and call. Each chain slot keeps a base configuration with its inverse Slater matrices
and the last configuration asked. A new configuration is always compared, site by site, with those two:
  - close to the base (at most two electrons moved per spin): determinant ratio, O(Nf);
  - close to the last one asked (its proposal was accepted): that one becomes the base by a rank-1 update, O(Nf^2);
  - neither: full evaluation.
The value returned therefore depends only on the configuration (up to rounding); inverses are recomputed
from scratch every REFRESH updates.

  --state python:host_state.py:build --params state.npz --kernel host_state.py:make_kernel
"""
import math
import os

import numba as nb
import numpy as np

SLOTS = 256          # calls with at most this many rows are treated as one row per chain
REFRESH = 400        # rank-1 updates between full recomputations of a slot
RMIN = 1e-7          # smaller determinant ratios are recomputed in full
RBIG = 100.0         # an accepted move that changes a determinant by more is recomputed in full (near-singular matrix)
_PARAMS = None


def _tables(lx, ly):
    n = lx * ly
    s = lambda x, y: (x % lx) * ly + y % ly
    a = np.empty((n, 4), np.int32)
    b = np.empty((n, 4), np.int32)
    for x in range(lx):
        for y in range(ly):
            i = s(x, y)
            a[i] = s(x + 1, y), s(x - 1, y), s(x, y + 1), s(x, y - 1)
            b[i] = s(x + 1, y + 1), s(x + 1, y - 1), s(x - 1, y + 1), s(x - 1, y - 1)
    return a, b


@nb.njit(cache=False, fastmath=True)
def _dot(a, b):
    s = 0.0
    for i in range(a.shape[0]):
        s += a[i] * b[i]
    return s


@nb.njit
def _pair(x, n, i, j):
    """doublon-holon pair on the bond (i, j)"""
    ui, di, uj, dj = x[n + i], x[i], x[n + j], x[j]
    return float(ui * di * (1 - uj) * (1 - dj) + uj * dj * (1 - ui) * (1 - di))


@nb.njit
def _full(x, M, g, Vc, Vs, n1, n2, occ, Ainv, ld, sg, Wc, Ws):
    n = Vc.shape[0]
    nf = M.shape[2]
    for s in range(2):
        k = 0
        for i in range(n):
            if x[s * n + i] > 0:
                occ[s, k] = i
                k += 1
        A = np.empty((nf, nf))
        for k in range(nf):
            A[k, :] = M[s, occ[s, k], :]
        sg[s], ld[s] = np.linalg.slogdet(A)
        if ld[s] > -1e100:
            Ainv[s, :, :] = np.linalg.inv(A).T      # row k: column k of the inverse
    nt = np.empty(n)
    st = np.empty(n)
    J = 0.0
    for i in range(n):
        nt[i] = x[n + i] + x[i]
        st[i] = x[n + i] - x[i]
        J += g[0] * (x[n + i] * x[i])
        for d in range(4):
            J += 0.5 * g[1] * _pair(x, n, i, n1[i, d]) + 0.5 * g[2] * _pair(x, n, i, n2[i, d])
    for i in range(n):
        Wc[i] = _dot(Vc[i], nt)
        Ws[i] = _dot(Vs[i], st)
        J += 0.5 * (nt[i] * Wc[i] + st[i] * Ws[i])
    return J


@nb.njit
def _diff(x, y, n, rem, add, cnt):
    """electrons to move to get from y to x, per spin; False if more than two"""
    for s in range(2):
        r = a = 0
        for i in range(n):
            u, v = x[s * n + i], y[s * n + i]
            if u != v:
                if v > 0:
                    if r == 2:
                        return False
                    rem[s, r] = i
                    r += 1
                else:
                    if a == 2:
                        return False
                    add[s, a] = i
                    a += 1
        if r != a:
            return False
        cnt[s] = r
    return True


@nb.njit
def _between(x, off, i, j):
    lo, hi = (i, j) if i < j else (j, i)
    c = 0
    for k in range(lo + 1, hi):
        c += x[off + k]
    return -1.0 if c & 1 else 1.0


@nb.njit
def _near(x, y, M, g, Vc, Vs, n1, n2, occ, Ainv, Wc, Ws, rem, add, cnt, rat):
    """(log|psi(x)/psi(y)| split as Jastrow part returned, determinant ratios with signs in rat)"""
    n = Vc.shape[0]
    nf = M.shape[2]
    sites = np.empty(8, np.int64)
    ns = 0
    for s in range(2):
        rat[s] = 1.0
        if cnt[s] == 0:
            continue
        K = np.zeros(2, np.int64)
        for a in range(cnt[s]):
            for k in range(nf):
                if occ[s, k] == rem[s, a]:
                    K[a] = k
                    break
            for i in (rem[s, a], add[s, a]):
                new = True
                for t in range(ns):
                    if sites[t] == i:
                        new = False
                if new:
                    sites[ns] = i
                    ns += 1
        o = s * n
        if cnt[s] == 1:
            rat[s] = _dot(M[s, add[s, 0]], Ainv[s, K[0]]) * _between(y, o, rem[s, 0], add[s, 0])
        else:
            r00 = _dot(M[s, add[s, 0]], Ainv[s, K[0]])
            r01 = _dot(M[s, add[s, 0]], Ainv[s, K[1]])
            r10 = _dot(M[s, add[s, 1]], Ainv[s, K[0]])
            r11 = _dot(M[s, add[s, 1]], Ainv[s, K[1]])
            z = y[o:o + n].copy()
            p = _between(z, 0, rem[s, 0], add[s, 0])
            z[rem[s, 0]] = 0
            z[add[s, 0]] = 1
            p *= _between(z, 0, rem[s, 1], add[s, 1])
            rat[s] = (r00 * r11 - r01 * r10) * p
    dj = 0.0
    for a in range(ns):
        i = sites[a]
        dn = float(x[i] + x[n + i] - y[i] - y[n + i])
        ds = float(x[n + i] - x[i] - y[n + i] + y[i])
        dj += g[0] * (x[i] * x[n + i] - y[i] * y[n + i]) + dn * Wc[i] + ds * Ws[i]
        for b in range(ns):
            j = sites[b]
            dj += 0.5 * dn * Vc[i, j] * (x[j] + x[n + j] - y[j] - y[n + j])
            dj += 0.5 * ds * Vs[i, j] * (x[n + j] - x[j] - y[n + j] + y[j])
        for tab, c in ((n1, g[1]), (n2, g[2])):
            for d in range(4):
                j = tab[i, d]
                seen = False
                for b in range(a):
                    if sites[b] == j:
                        seen = True
                if not seen:
                    dj += c * (_pair(x, n, i, j) - _pair(y, n, i, j))
    return dj


@nb.njit
def _move(x, y, M, Vc, Vs, occ, Ainv, Wc, Ws, rem, add, cnt):
    """rank-1 update of the inverses from y to x (at most one electron per spin); y becomes x"""
    n = Vc.shape[0]
    nf = M.shape[2]
    for s in range(2):
        if cnt[s] == 0:
            continue
        i, j = rem[s, 0], add[s, 0]
        k = 0
        while occ[s, k] != i:
            k += 1
        v = M[s, j]
        B = Ainv[s]
        r = _dot(v, B[k])
        for m in range(nf):
            B[k, m] /= r
        for l in range(nf):
            if l != k:
                f = _dot(v, B[l])
                for m in range(nf):
                    B[l, m] -= f * B[k, m]
        occ[s, k] = j
        z = 1.0 if s == 1 else -1.0
        for m in range(n):
            Wc[m] += Vc[j, m] - Vc[i, m]
            Ws[m] += z * (Vs[j, m] - Vs[i, m])
    y[:] = x


@nb.njit
def _chain_batch(x, out, M, g, Vc, Vs, n1, n2, state, base, last, occ, Ainv, ld, sg, J, Wc, Ws, lval):
    """state[b]: -1 empty, else the number of rank-1 updates since the last full evaluation. Slot SLOTS is a
    scratch slot: a batch of neighbours of one configuration (the verifier's checks) needs one full evaluation."""
    n = Vc.shape[0]
    rem = np.empty((2, 2), np.int64)
    add = np.empty((2, 2), np.int64)
    cnt = np.empty(2, np.int64)
    rat = np.empty(2)
    for b in range(x.shape[0]):
        xb = x[b]
        done = False
        for q in (b, SLOTS):
            if state[q] < 0:
                continue
            ok = _diff(xb, base[q], n, rem, add, cnt)
            if q == b and (not ok or cnt[0] + cnt[1] > 1):
                # was the last proposal accepted?
                r2 = np.empty((2, 2), np.int64)
                a2 = np.empty((2, 2), np.int64)
                c2 = np.empty(2, np.int64)
                if _diff(xb, last[q], n, r2, a2, c2) and (not ok or c2[0] + c2[1] < cnt[0] + cnt[1]):
                    if _diff(last[q], base[q], n, rem, add, cnt) and cnt[0] <= 1 and cnt[1] <= 1 and state[q] < REFRESH:
                        dj = _near(last[q], base[q], M, g, Vc, Vs, n1, n2, occ[q], Ainv[q], Wc[q], Ws[q], rem, add, cnt, rat)
                        if 1 / RBIG < abs(rat[0]) < RBIG and 1 / RBIG < abs(rat[1]) < RBIG:
                            for s in range(2):
                                ld[q, s] += math.log(abs(rat[s]))
                                if rat[s] < 0:
                                    sg[q, s] = -sg[q, s]
                            J[q] += dj
                            _move(last[q].copy(), base[q], M, Vc, Vs, occ[q], Ainv[q], Wc[q], Ws[q], rem, add, cnt)
                            state[q] += cnt[0] + cnt[1]
                        else:
                            base[q, :] = last[q]
                            J[q] = _full(base[q], M, g, Vc, Vs, n1, n2, occ[q], Ainv[q], ld[q], sg[q], Wc[q], Ws[q])
                            state[q] = 0
                    else:
                        base[q, :] = last[q]
                        J[q] = _full(base[q], M, g, Vc, Vs, n1, n2, occ[q], Ainv[q], ld[q], sg[q], Wc[q], Ws[q])
                        state[q] = 0
                    if not (ld[q, 0] > -1e100 and ld[q, 1] > -1e100):
                        state[q] = -1
                        continue
                    ok = _diff(xb, base[q], n, rem, add, cnt)
            if not ok:
                continue
            dj = _near(xb, base[q], M, g, Vc, Vs, n1, n2, occ[q], Ainv[q], Wc[q], Ws[q], rem, add, cnt, rat)
            if abs(rat[0]) > RMIN and abs(rat[1]) > RMIN:
                sgn = sg[q, 0] * sg[q, 1] * rat[0] * rat[1]
                out[b] = complex(ld[q, 0] + ld[q, 1] + J[q] + dj + math.log(abs(rat[0])) + math.log(abs(rat[1])),
                                 math.pi if sgn < 0 else 0.0)
                if q == b:
                    last[b, :] = xb
                done = True
                break
        if not done:
            q = SLOTS
            base[q, :] = xb
            J[q] = _full(xb, M, g, Vc, Vs, n1, n2, occ[q], Ainv[q], ld[q], sg[q], Wc[q], Ws[q])
            good = ld[q, 0] > -1e100 and ld[q, 1] > -1e100
            state[q] = 0 if good else -1
            out[b] = complex(ld[q, 0] + ld[q, 1] + J[q], math.pi if sg[q, 0] * sg[q, 1] < 0 else 0.0)
            near_last = state[b] >= 0 and _diff(xb, base[b], n, rem, add, cnt)
            if near_last:                       # only the ratio was tiny: keep the slot
                last[b, :] = xb
            elif good:
                state[b] = 0
                base[b, :] = xb
                last[b, :] = xb
                occ[b, :, :] = occ[q]
                Ainv[b, :, :, :] = Ainv[q]
                ld[b, :] = ld[q]
                sg[b, :] = sg[q]
                J[b] = J[q]
                Wc[b, :] = Wc[q]
                Ws[b, :] = Ws[q]
            else:
                state[b] = -1


@nb.njit(parallel=True)
def _big_batch(x, M, g, Vc, Vs, n1, n2, want_e, U):
    """full evaluation of every row: log psi, and the local energy where asked"""
    B = x.shape[0]
    n = Vc.shape[0]
    nf = M.shape[2]
    lp = np.empty(B, np.complex128)
    en = np.zeros(B)
    for b in nb.prange(B):
        occ = np.empty((2, nf), np.int64)
        Ainv = np.empty((2, nf, nf))
        ld = np.empty(2)
        sg = np.empty(2)
        Wc = np.empty(n)
        Ws = np.empty(n)
        y = x[b].copy()
        J = _full(y, M, g, Vc, Vs, n1, n2, occ, Ainv, ld, sg, Wc, Ws)
        lp[b] = complex(ld[0] + ld[1] + J, math.pi if sg[0] * sg[1] < 0 else 0.0)
        if want_e:
            e = 0.0
            for i in range(n):
                e += U * y[i] * y[n + i]
            rem = np.empty((2, 2), np.int64)
            add = np.empty((2, 2), np.int64)
            cnt = np.empty(2, np.int64)
            rat = np.empty(2)
            z = y.copy()
            for s in range(2):
                o = s * n
                cnt[0] = 0
                cnt[1] = 0
                cnt[s] = 1
                for k in range(nf):
                    i = occ[s, k]
                    for d in range(4):
                        j = n1[i, d]
                        if y[o + j] == 0:
                            z[o + i] = 0
                            z[o + j] = 1
                            rem[s, 0] = i
                            add[s, 0] = j
                            dj = _near(z, y, M, g, Vc, Vs, n1, n2, occ, Ainv, Wc, Ws, rem, add, cnt, rat)
                            # the hop's own fermion sign cancels the reordering sign in the determinant ratio
                            e -= rat[s] * _between(y, o, i, j) * math.exp(dj)
                            z[o + i] = 1
                            z[o + j] = 0
            en[b] = e
    return lp, en


@nb.njit(parallel=True)
def _runs(x, M, g, Vc, Vs, n1, n2, seg):
    """log psi of many rows in which neighbours of one configuration follow each other (a generic local-energy
    estimator's batches): each segment keeps the last fully evaluated row and takes ratios to it"""
    B = x.shape[0]
    n = Vc.shape[0]
    nf = M.shape[2]
    lp = np.empty(B, np.complex128)
    for q in nb.prange((B + seg - 1) // seg):
        occ = np.empty((2, nf), np.int64)
        Ainv = np.empty((2, nf, nf))
        ld = np.empty(2)
        sg = np.empty(2)
        Wc = np.empty(n)
        Ws = np.empty(n)
        rem = np.empty((2, 2), np.int64)
        add = np.empty((2, 2), np.int64)
        cnt = np.empty(2, np.int64)
        rat = np.empty(2)
        J = 0.0
        r = -1
        for b in range(q * seg, min(B, (q + 1) * seg)):
            if r >= 0 and _diff(x[b], x[r], n, rem, add, cnt):
                dj = _near(x[b], x[r], M, g, Vc, Vs, n1, n2, occ, Ainv, Wc, Ws, rem, add, cnt, rat)
                if abs(rat[0]) > RMIN and abs(rat[1]) > RMIN:
                    lp[b] = complex(ld[0] + ld[1] + J + dj + math.log(abs(rat[0])) + math.log(abs(rat[1])),
                                    math.pi if sg[0] * sg[1] * rat[0] * rat[1] < 0 else 0.0)
                    continue
                near_zero = True
            else:
                near_zero = False
            if near_zero:                      # keep the reference: this row is close to a node
                o2, A2 = np.empty((2, nf), np.int64), np.empty((2, nf, nf))
                l2, s2, w2, v2 = np.empty(2), np.empty(2), np.empty(n), np.empty(n)
                j2 = _full(x[b], M, g, Vc, Vs, n1, n2, o2, A2, l2, s2, w2, v2)
                lp[b] = complex(l2[0] + l2[1] + j2, math.pi if s2[0] * s2[1] < 0 else 0.0)
                continue
            J = _full(x[b], M, g, Vc, Vs, n1, n2, occ, Ainv, ld, sg, Wc, Ws)
            lp[b] = complex(ld[0] + ld[1] + J, math.pi if sg[0] * sg[1] < 0 else 0.0)
            r = b if ld[0] > -1e100 and ld[1] > -1e100 else -1
    return lp


def _load(path, instance):
    lx, ly = (int(v) for v in instance["lattice"].split("-", 1)[1].split("x"))
    b = instance.get("boundary", "P")
    if set(b) != {"P"}:
        raise ValueError("periodic boundaries only")
    p = np.load(path)
    M = np.ascontiguousarray(np.stack([p["M_dn"], p["M_up"]]), dtype=np.float64)       # down first, as the verifier
    g = np.array([float(p["g_gutz"]), float(p["g_dh1"]), float(p["g_dh2"])])
    n1, n2 = _tables(lx, ly)
    return (M, g, np.ascontiguousarray(p["Vc"], dtype=np.float64), np.ascontiguousarray(p["Vs"], dtype=np.float64),
            n1, n2)


def build(params_path, instance):
    global _PARAMS
    _PARAMS = params_path
    a = _load(params_path, instance)
    n, nf = a[0].shape[1:]
    m = SLOTS + 1
    st = (np.full(m, -1, np.int64), np.zeros((m, 2 * n), np.int8), np.zeros((m, 2 * n), np.int8),
          np.zeros((m, 2, nf), np.int64), np.zeros((m, 2, nf, nf)), np.zeros((m, 2)), np.zeros((m, 2)),
          np.zeros(m), np.zeros((m, n)), np.zeros((m, n)), np.zeros(m))

    def logpsi(x):
        x = np.ascontiguousarray(np.asarray(x, dtype=np.int8))
        if len(x) > SLOTS:
            return _runs(x, *a, max(256, -(-len(x) // nb.get_num_threads())))
        out = np.empty(len(x), np.complex128)
        _chain_batch(x, out, *a, *st)
        return out

    return logpsi


def make_kernel(model, instance):
    path = _PARAMS or os.path.join(os.path.dirname(os.path.abspath(__file__)), "state.npz")
    a = _load(path, instance)
    U = float(instance["params"]["U"])

    def kernel(variables, x):
        return _big_batch(np.ascontiguousarray(np.asarray(x, dtype=np.int8)), *a, True, U)[1]

    return kernel
