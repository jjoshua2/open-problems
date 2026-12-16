# SPDX-License-Identifier: Apache-2.0
"""Three-wave (bispectrum) density Jastrow on top of the SJB + neural Jastrow (+ neural backflow) state of nbf.py, any N_up, N_dn, rs.

  J3 = sum_t C_orb(t) Re[rho_a rho_b rho_c],  a + b + c = 0,  rho_k = N^-1/2 sum_i exp(i k.r_i)  (charge),
  spin triads Re[rhos_a rhos_b rho_c] with rhos_k = N^-1/2 sum_i s_i exp(i k.r_i) (s = +1 up, -1 down; even under global spin flip).
Coefficients are tied over C4v orbits of the square cell (inversion is the C2 element), so J3 keeps the cell symmetry; it is
translation invariant because the momenta sum to zero, and it only multiplies psi by exp(J3) > 0 (nodes unchanged).
Vectors: integer m != 0 with |m|^2 <= J3_M2 (env, default max(26, N/2)); spin triads only with all |m|^2 <= J3_M2S (default 13), k = 2 pi m (box units). J3_SPIN=1 (default 1 for unpolarised) adds spin triads.
Analytic derivatives:  grad_i J3 = Re sum_k i k e^{ik.r_i} (A_k + s_i As_k) / sqrt N,
  lap J3 = sum_t C Re[-(|a|^2+|b|^2+|c|^2) P_t] - 2/sqrt N [ (a.b) X_c + (a.c) X_b + (b.c) X_a ],
  X = |rho|^2 of the slot's own type (ccc: charge; ssc: X_c = |rho_c|^2, X_a = |rhos_a|^2, X_b = |rhos_b|^2).
"""
import os
import numpy as np
from numba import njit, prange
import heg2d_sjb as e
import nbf
import nj

N = e.N; NU = e.NU; ND = e.ND; L = e.L
M2 = int(os.environ.get('J3_M2', str(max(26, round(N / 2))))); M2S = int(os.environ.get('J3_M2S', '13')); SPIN = int(os.environ.get('J3_SPIN', '1' if ND > 0 and NU > 0 else '0'))
_G = [np.array(g) for g in ([[1, 0], [0, 1]], [[0, -1], [1, 0]], [[-1, 0], [0, -1]], [[0, 1], [-1, 0]],
                            [[1, 0], [0, -1]], [[-1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1], [-1, 0]])]


def _build():
    vecs = [(a, b) for a in range(-12, 13) for b in range(-12, 13) if 0 < a * a + b * b <= M2]
    idx = {v: i for i, v in enumerate(vecs)}; trip = []; orbit = {}
    def key_c(t):
        return min(tuple(sorted(tuple(int(z) for z in g @ np.array(v)) for v in t)) for g in _G)
    def key_s(sa, sb, c):
        best = None
        for g in _G:
            A = tuple(int(z) for z in g @ np.array(sa)); B = tuple(int(z) for z in g @ np.array(sb)); Cc = tuple(int(z) for z in g @ np.array(c))
            k = (tuple(sorted((A, B))), Cc); best = k if best is None or k < best else best
        return best
    seen = set()
    for a in vecs:
        for b in vecs:
            c = (-a[0] - b[0], -a[1] - b[1])
            if c not in idx: continue
            t = tuple(sorted((a, b, c)))
            if t not in seen:
                seen.add(t); k = ('c',) + key_c(t); orbit.setdefault(k, len(orbit)); trip.append((idx[t[0]], idx[t[1]], idx[t[2]], 0, orbit[k]))
            if SPIN and max(a[0] ** 2 + a[1] ** 2, b[0] ** 2 + b[1] ** 2, c[0] ** 2 + c[1] ** 2) <= M2S:
                ts = (tuple(sorted((a, b))), c)
                if ('s', ts) not in seen:
                    seen.add(('s', ts)); k = ('s',) + key_s(ts[0][0], ts[0][1], c); orbit.setdefault(k, len(orbit))
                    trip.append((idx[ts[0][0]], idx[ts[0][1]], idx[c], 1, orbit[k]))
    T = np.array(trip, dtype=np.int64); okeys = sorted(orbit, key=orbit.get)
    return np.array(vecs, float), T, okeys


TABLE = os.environ.get('J3_TABLE', '')
if TABLE:
    # precomputed (e.g. transferred / selected) triad table: VEC (K, 2) integer m, TRI (NT, 5) with renumbered orbits
    _t = np.load(TABLE); VEC, TRI = np.asarray(_t['VEC'], float), np.asarray(_t['TRI'], np.int64); OKEYS = [tuple(k) for k in _t['OKEYS']]
    M2 = int(_t['M2']); M2S = int(_t['M2S']); SPIN = int(_t['SPIN'])
else:
    VEC, TRI, OKEYS = _build()
K = len(VEC); KV = 2 * np.pi * VEC; NT = len(TRI); NO = len(OKEYS)
TA = TRI[:, 0].copy(); TB = TRI[:, 1].copy(); TC = TRI[:, 2].copy(); TY = TRI[:, 3].copy(); TO = TRI[:, 4].copy()
SG = np.where(np.arange(N) < NU, 1., -1.)
SQ = np.sqrt(N)
SGC = SG.astype(np.complex128)


@njit(cache=False)
def rhos(x):
    ph = x @ KV.T; E = np.cos(ph) + 1j * np.sin(ph); rc = E.sum(0) / SQ; rs = (SGC @ E) / SQ
    return E, rc, rs


@njit(cache=False)
def value(x, C):
    E, rc, rs = rhos(x); J = 0.
    for t in range(NT):
        if TY[t] == 0: J += C[TO[t]] * (rc[TA[t]] * rc[TB[t]] * rc[TC[t]]).real
        else: J += C[TO[t]] * (rs[TA[t]] * rs[TB[t]] * rc[TC[t]]).real
    return J


@njit(cache=False)
def derivs(x, C):
    """J3, gradient (2N, box units), Laplacian, orbit observables (dJ3/dC)."""
    E, rc, rs = rhos(x); A = np.zeros(K, np.complex128); As = np.zeros(K, np.complex128); J = 0.; lap = 0.; obs = np.zeros(NO)
    for t in range(NT):
        a = TA[t]; b = TB[t]; c = TC[t]; cf = C[TO[t]]
        ka = KV[a]; kb = KV[b]; kc = KV[c]; kk = ka @ ka + kb @ kb + kc @ kc
        if TY[t] == 0:
            P = rc[a] * rc[b] * rc[c]; A[a] += cf * rc[b] * rc[c]; A[b] += cf * rc[a] * rc[c]; A[c] += cf * rc[a] * rc[b]
            X = (ka @ kb) * abs(rc[c]) ** 2 + (ka @ kc) * abs(rc[b]) ** 2 + (kb @ kc) * abs(rc[a]) ** 2
        else:
            P = rs[a] * rs[b] * rc[c]; As[a] += cf * rs[b] * rc[c]; As[b] += cf * rs[a] * rc[c]; A[c] += cf * rs[a] * rs[b]
            X = (ka @ kb) * abs(rc[c]) ** 2 + (ka @ kc) * abs(rs[b]) ** 2 + (kb @ kc) * abs(rs[a]) ** 2
        obs[TO[t]] += P.real; J += cf * P.real; lap += cf * (-kk * P.real - 2 * X / SQ)
    g = np.zeros(2 * N)
    for i in range(N):
        gx = 0.; gy = 0.
        for k in range(K):
            z = 1j * E[i, k] * (A[k] + SG[i] * As[k]); gx += (z * KV[k, 0]).real; gy += (z * KV[k, 1]).real
        g[2 * i] = gx / SQ; g[2 * i + 1] = gy / SQ
    return J, g, lap, obs


@njit(cache=False)
def logamp(x, u, c, p, w, bb, a, bc, C):
    return nbf.logamp(x, u, c, p, w, bb, a, bc) + value(x, C)


@njit(cache=False)
def energy_obs(x, u, c, p, w, bb, a, bc, C):
    """local energy per electron with J3, bc observables, neural observables, J3 orbit observables, low-k spin power."""
    t, g, gy, v, h = nbf.kinetic_bf(x, u, c, p, bc); gg, ll, nobs = nj.corr_derivs(x, w, bb, a)
    J3, g3, l3, o3 = derivs(x, C); gt = g + gg
    Eb = t + nbf.potential(x) / (L * N) - (ll + 2 * np.dot(g, gg) + np.dot(gg, gg)) / (2 * L * L * N)
    E3 = Eb - (l3 + 2 * np.dot(gt, g3) + np.dot(g3, g3)) / (2 * L * L * N)
    return E3, nbf.parameter_obs(v, h, gy), nobs, o3


@njit(cache=False)
def spin_power(x):
    E, rc, rs = rhos(x); s = 0.
    for k in range(K):
        if VEC[k, 0] ** 2 + VEC[k, 1] ** 2 <= 1.5: s += abs(rs[k]) ** 2
    return s


@njit(cache=False, parallel=True)
def sample(seeds, starts, P, bc, C, burn, n, thin, step, adapt, swap_every, want_obs):
    u, c, p, w, bb, a = P; H = len(a); nc = len(seeds)
    E = np.empty((nc, n)); O3 = np.zeros((nc, n if want_obs else 1, NO)); ON = np.zeros((nc, n if want_obs > 1 else 1, (nj.D + 2) * H))
    OB = np.zeros((nc, n if want_obs > 1 else 1, nbf.C * nbf.HH)); SP = np.empty((nc, n))
    acc = np.empty(nc); ends = starts.copy(); steps = np.empty(nc)
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = logamp(x, u, c, p, w, bb, a, bc, C); ok = 0; burnok = 0; delta = step
        for k in range(burn + n * thin):
            if swap_every > 0 and NU > 0 and ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(NU); idn = NU + np.random.randint(ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = logamp(y, u, c, p, w, bb, a, bc, C)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (N, 2))) % 1.; l1 = logamp(y, u, c, p, w, bb, a, bc, C)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
                    else: ok += 1
            if adapt and k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin; e_, ob, on, o3 = energy_obs(x, u, c, p, w, bb, a, bc, C); E[ch, j] = e_; SP[ch, j] = spin_power(x)
                if want_obs: O3[ch, j] = o3
                if want_obs > 1: ON[ch, j] = on; OB[ch, j] = ob
        ends[ch] = x; acc[ch] = ok / (n * thin); steps[ch] = delta
    return E, O3, ON, OB, SP, acc, ends, steps


@njit(cache=False, parallel=True)
def sample_paired(seeds, starts, PA, bcA, CA, PB, bcB, CB, burn, n, thin, step, swap_every):
    uA, cA, pA, wA, bA, aA = PA; uB, cB, pB, wB, bB, aB = PB
    nc = len(seeds); EA = np.empty((nc, n)); EB = np.empty((nc, n)); LW = np.empty((nc, n)); SP = np.empty((nc, n))
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = logamp(x, uA, cA, pA, wA, bA, aA, bcA, CA); delta = step; burnok = 0
        for k in range(burn + n * thin):
            if swap_every > 0 and NU > 0 and ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(NU); idn = NU + np.random.randint(ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = logamp(y, uA, cA, pA, wA, bA, aA, bcA, CA)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (N, 2))) % 1.; l1 = logamp(y, uA, cA, pA, wA, bA, aA, bcA, CA)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
            if k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin
                EA[ch, j] = energy_obs(x, uA, cA, pA, wA, bA, aA, bcA, CA)[0]; EB[ch, j] = energy_obs(x, uB, cB, pB, wB, bB, aB, bcB, CB)[0]
                LW[ch, j] = 2 * (logamp(x, uB, cB, pB, wB, bB, aB, bcB, CB) - l); SP[ch, j] = spin_power(x)
    return EA, EB, LW, SP
