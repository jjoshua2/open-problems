# SPDX-License-Identifier: Apache-2.0
"""CPU (numba) VMC for the extended Slater-Jastrow-backflow state of QMBL's HEG2D (square cell, Gamma twist),
for any closed-shell N_up, N_dn (including fully polarised) and any rs.

Generalises jjoshua2/open-problems research/heg2d-rs50 (evaluate.py, train.py; Apache-2.0), which was written for
N_up = N_dn = 13, and that in turn adapts patunz/qmbl-heg2d (Apache-2.0). Unit-cell coordinates x = r / L.

  log psi = sum_{i<j} u_s(t_ij) + sum_{G in 8 shells, half set} [p_c(G) (|rho_G|^2 - N) + p_s(G) (|rho^s_G|^2 - N)]
            + 0.5 w sum_i |F_i|^2 + log|det_up(y)| + log|det_dn(y)|,
  t = 2 |d_ij| (minimum image, unit cell), u_s(t) = (t - 1)^3 poly(uc[s], t), F_i = sum_j eta_s(t_ij) d_ij,
  eta_s(t) = (t - 1)^3 poly(ec[s], t), y = x + F;  s = 0 parallel, 1 antiparallel spins.
Cusp: -2 (uc[s,1] - 3 uc[s,0]) / L = 1/3 (parallel), 1 (antiparallel).
The instance is read from the JSON file in the environment variable HEG_INSTANCE.
"""
import os, json, math
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from scipy.special import erfc
from numba import njit, prange

INST = json.load(open(os.environ['HEG_INSTANCE']))
assert INST['model'] == 'HEG2D' and INST['lattice'] == 'square' and INST['params'].get('twist', 'Gamma') == 'Gamma'
NU = int(INST['params']['N_up']); ND = int(INST['params']['N_dn']); RS = float(INST['params']['rs'])
N = NU + ND; L = math.sqrt(N * math.pi) * RS
SPIN = np.array([1.0] * NU + [-1.0] * ND)


def closed_shell_half(ns):
    m = np.array([(a, b) for a in range(-8, 9) for b in range(-8, 9)]); e = np.sum(m ** 2, 1)
    o = np.lexsort((m[:, 1], m[:, 0], e)); m, e = m[o], e[o]
    if ns == 0: return np.zeros((0, 2))
    assert e[ns] != e[ns - 1], f'{ns} electrons do not fill a closed shell'
    half = [v for v in m[:ns] if v[0] > 0 or (v[0] == 0 and v[1] > 0)]
    assert 1 + 2 * len(half) == ns
    return 2 * np.pi * np.array(half, dtype=float).reshape(-1, 2)


KU = closed_shell_half(NU); KD = closed_shell_half(ND)
KMAX = max(len(KU), len(KD), 1)
KS = np.zeros((2, KMAX, 2)); KS[0, :len(KU)] = KU; KS[1, :len(KD)] = KD
NK = np.array([len(KU), len(KD)]); NS_ = np.array([NU, ND]); OFF = np.array([0, NU])
SHELLS = (1, 2, 4, 5, 8, 9, 10, 13)
g = []; sh = []
for i in range(-4, 5):
    for j in range(-4, 5):
        if i * i + j * j in SHELLS and (i > 0 or (i == 0 and j > 0)):
            g.append([i, j]); sh.append(SHELLS.index(i * i + j * j))
G = 2 * np.pi * np.array(g, dtype=float); SH = np.array(sh)
# Ewald (unit cell, energies in units of 1 / L)
a = 3.5; R = np.array([(i, j) for i in range(-2, 3) for j in range(-2, 3)], float)
rr = np.linalg.norm(R, axis=1); real_self = np.sum(erfc(a * rr[rr > 0]) / rr[rr > 0])
rg = np.array([(i, j) for i in range(-7, 8) for j in range(-7, 8) if i > 0 or (i == 0 and j > 0)], float) * 2 * np.pi
norm = np.linalg.norm(rg, axis=1); w = 2 * np.pi * erfc(norm / (2 * a)) / norm
CONST = N / 2 * real_self - N * a / np.sqrt(np.pi) - N * N * np.sqrt(np.pi) / a
keep = w > 1e-15; RG = rg[keep]; W = w[keep]
NPAR = 49


@njit(cache=False, inline='always')
def poly(c, t):
    if t >= 1.: return 0.
    v = 0.
    for i in range(len(c) - 1, -1, -1): v = v * t + c[i]
    return (t - 1.) ** 3 * v


@njit(cache=False, inline='always')
def pairs(i, j):
    return 0 if SPIN[i] == SPIN[j] else 1


@njit(cache=False)
def slater(y, s):
    n = NS_[s]; o = OFF[s]; mat = np.ones((n, n))
    for i in range(n):
        for k in range(NK[s]):
            ph = y[o + i, 0] * KS[s, k, 0] + y[o + i, 1] * KS[s, k, 1]
            mat[i, k + 1] = np.cos(ph); mat[i, k + 1 + NK[s]] = np.sin(ph)
    return mat


@njit(cache=False)
def logpsi(x, uc, ec, p):
    y = x.copy(); J = 0.
    for i in range(N):
        for j in range(i):
            dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]; dx -= np.rint(dx); dy -= np.rint(dy)
            t = 2 * np.sqrt(dx * dx + dy * dy); s = pairs(i, j); u = poly(uc[s], t); e = poly(ec[s], t); J += u
            y[i, 0] += e * dx; y[j, 0] -= e * dx; y[i, 1] += e * dy; y[j, 1] -= e * dy
    J += 0.5 * p[16] * np.sum((y - x) ** 2)
    for k in range(len(G)):
        re = 0.; im = 0.; rs = 0.; is_ = 0.
        for i in range(N):
            ph = x[i, 0] * G[k, 0] + x[i, 1] * G[k, 1]; co = np.cos(ph); si = np.sin(ph)
            re += co; im += si; rs += SPIN[i] * co; is_ += SPIN[i] * si
        J += p[SH[k]] * (re * re + im * im - N) + p[8 + SH[k]] * (rs * rs + is_ * is_ - N)
    sign = 1.
    for s in range(2):
        if NS_[s] == 0: continue
        sg, l = np.linalg.slogdet(slater(y, s)); sign *= sg; J += l
    return sign, J


@njit(cache=False)
def potential(x):
    v = CONST
    for i in range(N):
        for j in range(i):
            dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]; dx -= np.rint(dx); dy -= np.rint(dy)
            for k in range(len(R)):
                xx = dx + R[k, 0]; yy = dy + R[k, 1]; r = np.sqrt(xx * xx + yy * yy); v += math.erfc(a * r) / r
    for k in range(len(RG)):
        re = 0.; im = 0.
        for i in range(N):
            ph = x[i, 0] * RG[k, 0] + x[i, 1] * RG[k, 1]; re += np.cos(ph); im += np.sin(ph)
        v += W[k] * (re * re + im * im)
    return v


@njit(cache=False, inline='always')
def poly_d(c, t):
    if t >= 1.: return 0., 0., 0.
    p = 0.; d = 0.; dd = 0.
    for i in range(len(c) - 1, -1, -1):
        dd = dd * t + 2 * d; d = d * t + p; p = p * t + c[i]
    z = t - 1
    return z ** 3 * p, 2 * (3 * z * z * p + z ** 3 * d), 4 * (6 * z * p + 6 * z * z * d + z ** 3 * dd)


@njit(cache=False)
def kinetic(x, u, c, p):
    y = x.copy(); J = np.eye(2 * N); ly = np.zeros(2 * N); gj = np.zeros(2 * N); lj = 0.
    for i in range(N):
        for j in range(i):
            dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]; dx -= np.rint(dx); dy -= np.rint(dy)
            r = np.sqrt(dx * dx + dy * dy); t = 2 * r
            if t >= 1.: continue
            s = pairs(i, j); _, up, upp = poly_d(u[s], t); eta, ep, epp = poly_d(c[s], t)
            d = np.array([dx, dy]); lj += 2 * (upp + up / r)
            for a_ in range(2):
                q = up * d[a_] / r; gj[2 * i + a_] += q; gj[2 * j + a_] -= q; y[i, a_] += eta * d[a_]; y[j, a_] -= eta * d[a_]
                v = 2 * (epp + 3 * ep / r) * d[a_]; ly[2 * i + a_] += v; ly[2 * j + a_] -= v
                for b in range(2):
                    v = ep * d[a_] * d[b] / r
                    if a_ == b: v += eta
                    J[2 * i + a_, 2 * i + b] += v; J[2 * j + a_, 2 * j + b] += v; J[2 * i + a_, 2 * j + b] -= v; J[2 * j + a_, 2 * i + b] -= v
    F = (y - x).ravel(); JF = J - np.eye(2 * N); w3 = p[16]; gj += w3 * (JF.T @ F); lj += w3 * (np.sum(JF * JF) + np.dot(F, ly))
    for k in range(len(G)):
        re = 0.; im = 0.; rs = 0.; is_ = 0.; cs = np.empty(N); ss = np.empty(N)
        for i in range(N):
            ph = x[i, 0] * G[k, 0] + x[i, 1] * G[k, 1]; cs[i] = np.cos(ph); ss[i] = np.sin(ph)
            re += cs[i]; im += ss[i]; rs += SPIN[i] * cs[i]; is_ += SPIN[i] * ss[i]
        wc = p[SH[k]]; ws = p[8 + SH[k]]; k2 = np.sum(G[k] ** 2)
        lj += -2 * k2 * (wc * (re * re + im * im - N) + ws * (rs * rs + is_ * is_ - N))
        for i in range(N):
            for a_ in range(2):
                gj[2 * i + a_] += 2 * (wc * (im * cs[i] - re * ss[i]) + ws * SPIN[i] * (is_ * cs[i] - rs * ss[i])) * G[k, a_]
    gy = np.zeros(2 * N); H = np.zeros((2 * N, 2 * N))
    for s in range(2):
        n = NS_[s]; o = OFF[s]
        if n == 0: continue
        nk = NK[s]
        mat = np.ones((n, n)); dmat = np.zeros((2, n, n)); ddmat = np.zeros((2, 2, n, n))
        for i in range(n):
            for k in range(nk):
                ph = y[o + i, 0] * KS[s, k, 0] + y[o + i, 1] * KS[s, k, 1]; co = np.cos(ph); si = np.sin(ph)
                mat[i, k + 1] = co; mat[i, k + 1 + nk] = si
                for a_ in range(2):
                    dmat[a_, i, k + 1] = -si * KS[s, k, a_]; dmat[a_, i, k + 1 + nk] = co * KS[s, k, a_]
                    for b in range(2):
                        ddmat[a_, b, i, k + 1] = -co * KS[s, k, a_] * KS[s, k, b]; ddmat[a_, b, i, k + 1 + nk] = -si * KS[s, k, a_] * KS[s, k, b]
        inv = np.linalg.inv(mat); D = np.zeros((2, n, n))
        for a_ in range(2): D[a_] = dmat[a_] @ inv
        for i in range(n):
            for a_ in range(2):
                ii = 2 * (o + i) + a_; gy[ii] = D[a_, i, i]
                for j in range(n):
                    for b in range(2):
                        jj = 2 * (o + j) + b; v = -D[a_, i, j] * D[b, j, i]
                        if i == j:
                            for k in range(n): v += ddmat[a_, b, i, k] * inv[k, i]
                        H[ii, jj] = v
    gx = J.T @ gy + gj; lap = np.sum(H * (J @ J.T)) + np.dot(gy, ly) + lj
    return -0.5 * (lap + np.dot(gx, gx)) / (L * L * N), 0.5 * np.dot(gx, gx) / (L * L * N)


@njit(cache=False)
def energy(x, u, c, p):
    k, kg = kinetic(x, u, c, p)
    return k + potential(x) / (L * N), kg


@njit(cache=False)
def energy_fd(x, uc, ec, p, h=1e-4):
    sg, l = logpsi(x, uc, ec, p); lap = 0.
    for i in range(N):
        for j in range(2):
            old = x[i, j]; x[i, j] = old + h; sp, lp = logpsi(x, uc, ec, p); x[i, j] = old - h; sm, lm = logpsi(x, uc, ec, p); x[i, j] = old
            lap += (sp * sg * np.exp(lp - l) + sm * sg * np.exp(lm - l) - 2.) / h ** 2
    return -lap / (2 * L ** 2 * N) + potential(x) / (L * N)


def stats(x):
    cm = x.mean(axis=1); sem = float(cm.std(ddof=1) / np.sqrt(len(cm))); blocks = {}
    for b in [10, 20, 50, 100, 200, 400]:
        k = x.shape[1] // b
        if k >= 2:
            v = x[:, :k * b].reshape(-1, b).mean(axis=1); blocks[str(b)] = float(v.std(ddof=1) / np.sqrt(len(v)))
    return {'mean': float(x.mean()), 'chain_sem': sem, 'block_sem': blocks, 'sem': max([sem] + list(blocks.values())),
            'sd': float(x.std(ddof=1)), 'first_half': float(x[:, :x.shape[1] // 2].mean()),
            'second_half': float(x[:, x.shape[1] // 2:].mean()), 'chain_means': cm.tolist()}


def check_cusp(u):
    assert np.allclose(-2 * (u[:, 1] - 3 * u[:, 0]) / L, [1 / 3, 1], rtol=0, atol=1e-10)


def from_patunz(z):
    """state.py (patunz/qmbl-heg2d) parameters -> (uc, ec, p) of this module (exact: same psi)."""
    Lc = L / 2
    def full_u(free, gamma):
        a0 = free[0]; a1 = (3 * Lc ** 2 * a0 - gamma) / Lc ** 3
        return np.concatenate([free[:1], [a1], free[1:]])
    uc = np.zeros((2, 9)); ec = np.zeros((2, 8)); p = np.zeros(17)
    for s, (ku, ke, gm) in enumerate((('u_par', 'eta_par', 1 / 3), ('u_anti', 'eta_anti', 1.0))):
        cu = full_u(np.asarray(z[ku]), gm); uc[s, :len(cu)] = cu * Lc ** (np.arange(len(cu)) + 3)
        ce = np.asarray(z[ke]); ec[s, :len(ce)] = ce * Lc ** (np.arange(len(ce)) + 3)   # eta is dimensionless
    pp = np.asarray(z['p']); p[:len(pp)] = pp
    if 'ps' in z: p[8:8 + len(z['ps'])] = np.asarray(z['ps'])
    if 'w' in z: p[16] = float(np.asarray(z['w']).ravel()[0]) * L ** 2      # F in bohr -> unit cell
    return uc, ec, p
