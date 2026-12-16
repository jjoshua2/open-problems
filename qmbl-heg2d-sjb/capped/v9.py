# SPDX-License-Identifier: Apache-2.0
"""V9: Gaussian backflow path with a path-averaged many-electron amplitude, after the recurrent three-wave backflow of wbf.py; any N_up, N_dn, rs.

Port of Codex's HEG2D-path layer (quantum-many-body-leaderboard/open-problems@77639ee, HEG2D-path/evolve/{pathRound,split}/state.py, Apache-2.0).
Fractional coordinates x = r / L, Codex (N = 26):
  U_b(x) = (2 pi / 26) sum_{i,j} sum_{m} exp(-4 pi^2 b |x_i - x_j + m|^2) - 13      (i = j included; images -1, 0, 1 per component)
  x_{j+1} = x_j + 1.5 grad U_2(x_j) / (384 pi^2),  j = 0..7      (8 steps, motion with b = 2 only)
  log psi(x_8) = log psi_18(x_0) - 2 sum_b [a_b U_b(x_0) + c_b M_b],  M_b = (1/7) sum_{j=1..7} U_b(x_j)
  pathRound: a_2 = -7, c_2 = 8 (a_1 = c_1 = 0);  split: (a_1, a_2, c_1, c_2) = (1.4714, -8.1597, -1.1054, 8.8173).
Here (as V8): the motion acts forward on the determinant coordinates only (after nbf and wbf), with s = -1 (V9_SIGN), so the determinant sees
~ x_0 = push^-1(x); the amplitude is a function of the physical positions computed on its own path p_0 = x, p_{j+1} = p_j + s h grad U_2(p_j)
(same h, n), with the a-term at the far end p_n (~ Codex x_0) and M_b over p_1..p_{n-1} (~ Codex x_{n-1}..x_1).  V9_AFIRST=1 puts the
a-term at p_0 (Codex's forward convention; used with V9_SIGN=+1 in the check).
Kernel exp(-|d|^2 / lam2_b): lam2_b = (26/N) / (4 pi^2 b) (width fixed in r_s: 1.438 r_s / sqrt(b)), c = 2 pi / 26 for every N and b,
h = 1.5 lam2_2 / 48 = (26/N) / (256 pi^2).  Env: V9_LAM1 (b=1 width^2), V9_C, V9_SIGN, V9_AFIRST, V9_SPLIT.
Runtime parameters v9 = [h, a2, c2, a1, c1, n]. Observables: d log psi / d h (determinant motion + amplitude path), -2 U_2(p_a), -2 M_2, -2 U_1(p_a), -2 M_1.
"""
import os, re
import numpy as np
from numba import njit
import wbf
from wbf import *
from wbf import push_derivs, push

LAM1 = float(os.environ.get('V9_LAM1', str((26. / N) / (4 * np.pi ** 2))))
LAM2 = LAM1 / 2.
CPREF = float(os.environ.get('V9_C', str(2 * np.pi / 26)))
SGN = float(os.environ.get('V9_SIGN', '-1'))
AFIRST = int(os.environ.get('V9_AFIRST', '0'))
H0 = 1.5 * LAM2 / 48.; NO9 = 5
SPLIT_OBS = int(os.environ.get('V9_SPLIT', '1')) == 1   # always evaluate the b = 1 terms (their observables), also at a1 = c1 = 0
ROUND = np.array([H0, -7., 8., 0., 0., 8.])
SPLIT = np.array([H0, -8.159706625135145, 8.817293830474972, 1.4713933168621949, -1.105422305760823, 8.])


@njit(cache=False)
def _k1(d, lam2):
    d = d - np.rint(d); k0 = 0.; k1 = 0.; k2 = 0.; k3 = 0.
    for o in range(-1, 2):
        r = d + o; e = np.exp(-r * r / lam2)
        k0 += e; k1 += -2 * r / lam2 * e; k2 += (4 * r * r / lam2 ** 2 - 2 / lam2) * e; k3 += (-8 * r ** 3 / lam2 ** 3 + 12 * r / lam2 ** 2) * e
    return k0, k1, k2, k3


@njit(cache=False)
def kernel(z, lam2):
    """U, grad U (N, 2), Laplacian of U"""
    U = 0.; g = np.zeros((N, 2)); lap = 0.
    a0, a1, a2, a3 = _k1(0., lam2)
    for i in range(N):
        U += CPREF * a0 * a0
        for j in range(i):
            x0, x1, x2, x3 = _k1(z[i, 0] - z[j, 0], lam2); y0, y1, y2, y3 = _k1(z[i, 1] - z[j, 1], lam2)
            U += 2 * CPREF * x0 * y0
            gx = 2 * CPREF * x1 * y0; gy = 2 * CPREF * x0 * y1
            g[i, 0] += gx; g[i, 1] += gy; g[j, 0] -= gx; g[j, 1] -= gy
            lap += 4 * CPREF * (x2 * y0 + x0 * y2)
    return U - N / 2., g, lap


@njit(cache=False)
def v9_push(z, v9):
    for s in range(int(v9[5])): z = z + SGN * v9[0] * kernel(z, LAM2)[1]
    return z


@njit(cache=False)
def v9_step(z, J, lap, D, h):
    n2 = 2 * N; kap = 2 * CPREF * SGN * h
    u = np.zeros(n2); H = np.zeros((n2, n2)); T = np.zeros(n2)
    for i in range(N):
        for j in range(i):
            x0, x1, x2, x3 = _k1(z[i, 0] - z[j, 0], LAM2); y0, y1, y2, y3 = _k1(z[i, 1] - z[j, 1], LAM2)
            g0 = x1 * y0; g1 = x0 * y1
            u[2 * i] += kap * g0; u[2 * i + 1] += kap * g1; u[2 * j] -= kap * g0; u[2 * j + 1] -= kap * g1
            hxx = x2 * y0; hxy = x1 * y1; hyy = x0 * y2
            for a in range(2):
                for b in range(2):
                    v = kap * (hxx if a + b == 0 else (hyy if a + b == 2 else hxy))
                    H[2 * i + a, 2 * i + b] += v; H[2 * j + a, 2 * j + b] += v; H[2 * i + a, 2 * j + b] -= v; H[2 * j + a, 2 * i + b] -= v
            m00 = 0.; m01 = 0.; m11 = 0.
            for nn in range(n2):
                d0 = J[2 * i, nn] - J[2 * j, nn]; d1 = J[2 * i + 1, nn] - J[2 * j + 1, nn]
                m00 += d0 * d0; m01 += d0 * d1; m11 += d1 * d1
            txxx = x3 * y0; txxy = x2 * y1; txyy = x1 * y2; tyyy = x0 * y3
            t0 = kap * (txxx * m00 + 2 * txxy * m01 + txyy * m11)
            t1 = kap * (txxy * m00 + 2 * txyy * m01 + tyyy * m11)
            T[2 * i] += t0; T[2 * i + 1] += t1; T[2 * j] -= t0; T[2 * j + 1] -= t1
    if h != 0.:
        du = u / h
    else:
        du = SGN * kernel(z, LAM2)[1].ravel()
    lap2 = lap + H @ lap + T; J2 = J + H @ J; D2 = D + H @ D
    D2[:, 0] += du
    return z + u.reshape(N, 2), J2, lap2, D2


@njit(cache=False)
def v9_push_derivs(y, J, ly, v9):
    D = np.zeros((2 * N, 1)); z = y.copy()
    for s in range(int(v9[5])): z, J, ly, D = v9_step(z, J, ly, D, v9[0])
    return z, J, ly, D


@njit(cache=False)
def upoint(z, J, lap, D, lam2):
    """U(z(x)) - N/2, its gradient and Laplacian in x, and dU/dh, given J = dz/dx, lap = Lap_x z, D = dz/dh"""
    n2 = 2 * N; U = 0.; gz = np.zeros(n2); tr = 0.
    a0, a1, a2, a3 = _k1(0., lam2)
    for i in range(N):
        U += CPREF * a0 * a0
        for j in range(i):
            x0, x1, x2, x3 = _k1(z[i, 0] - z[j, 0], lam2); y0, y1, y2, y3 = _k1(z[i, 1] - z[j, 1], lam2)
            U += 2 * CPREF * x0 * y0
            gx = 2 * CPREF * x1 * y0; gy = 2 * CPREF * x0 * y1
            gz[2 * i] += gx; gz[2 * i + 1] += gy; gz[2 * j] -= gx; gz[2 * j + 1] -= gy
            m00 = 0.; m01 = 0.; m11 = 0.
            for nn in range(n2):
                d0 = J[2 * i, nn] - J[2 * j, nn]; d1 = J[2 * i + 1, nn] - J[2 * j + 1, nn]
                m00 += d0 * d0; m01 += d0 * d1; m11 += d1 * d1
            tr += 2 * CPREF * (x2 * y0 * m00 + 2 * x1 * y1 * m01 + x0 * y2 * m11)
    return U - N / 2., J.T @ gz, tr + np.dot(gz, lap), np.dot(gz, D[:, 0])


@njit(cache=False)
def upoint_value(z, lam2):
    return kernel(z, lam2)[0]


@njit(cache=False)
def amp_value(x, v9):
    """-2 sum_b [a_b U_b(p_a) + c_b M_b] and the observables (values only)"""
    n = int(v9[5]); O = np.zeros(NO9)
    if n == 0: return 0., O
    split = SPLIT_OBS or v9[3] != 0. or v9[4] != 0.; z = x.copy()
    for s in range(n + 1):
        ia = (AFIRST == 1 and s == 0) or (AFIRST == 0 and s == n); im = 0 < s < n
        if ia or im:
            U2 = kernel(z, LAM2)[0]; U1 = kernel(z, LAM1)[0] if split else 0.
            if ia: O[1] += -2 * U2; O[3] += -2 * U1
            if im: O[2] += -2 * U2 / (n - 1); O[4] += -2 * U1 / (n - 1)
        if s < n: z = z + SGN * v9[0] * kernel(z, LAM2)[1]
    return v9[1] * O[1] + v9[2] * O[2] + v9[3] * O[3] + v9[4] * O[4], O


@njit(cache=False)
def amp_derivs(x, v9):
    """amplitude A, grad_x A (2N), Lap_x A, observables [dA/dh, -2U2(p_a), -2M2, -2U1(p_a), -2M1]"""
    n = int(v9[5]); n2 = 2 * N; O = np.zeros(NO9); gA = np.zeros(n2); lA = 0.
    if n == 0: return 0., gA, lA, O
    split = SPLIT_OBS or v9[3] != 0. or v9[4] != 0.; z = x.copy(); J = np.eye(n2); lap = np.zeros(n2); D = np.zeros((n2, 1))
    for s in range(n + 1):
        ia = (AFIRST == 1 and s == 0) or (AFIRST == 0 and s == n); im = 0 < s < n
        if ia or im:
            w2 = (v9[1] if ia else 0.) + (v9[2] / (n - 1) if im else 0.); w1 = (v9[3] if ia else 0.) + (v9[4] / (n - 1) if im else 0.)
            U2, g2, l2, d2 = upoint(z, J, lap, D, LAM2)
            gA += -2 * w2 * g2; lA += -2 * w2 * l2; O[0] += -2 * w2 * d2
            if ia: O[1] += -2 * U2
            if im: O[2] += -2 * U2 / (n - 1)
            if split:
                U1, g1, l1, d1 = upoint(z, J, lap, D, LAM1)
                gA += -2 * w1 * g1; lA += -2 * w1 * l1; O[0] += -2 * w1 * d1
                if ia: O[3] += -2 * U1
                if im: O[4] += -2 * U1 / (n - 1)
        if s < n: z, J, lap, D = v9_step(z, J, lap, D, v9[0])
    return v9[1] * O[1] + v9[2] * O[2] + v9[3] * O[3] + v9[4] * O[4], gA, lA, O


_src = open(wbf.__file__).read()
def _fn(name):
    m = re.search(r'@njit\(cache=False(?:, parallel=True)?\)\ndef ' + name + r'\(.*?(?=\n\n\n|\Z)', _src, re.S); return m.group(0)
_gen = []
k = _fn('kinetic_wbf').replace('def kinetic_wbf(x, u, c, p, bc, pf):', 'def kinetic9(x, u, c, p, bc, pf, v9):')
k = k.replace('y, J, ly, Dp = push_derivs(y, J, ly, pf)', 'y, J, ly, Dp = push_derivs(y, J, ly, pf)\n    y, J, ly, Dp = v9_push_derivs(y, J, ly, v9)')
assert 'v9_push_derivs' in k; _gen.append(k)
l = _fn('logpsi_wbf').replace('def logpsi_wbf(x, uc, ec, p, extra, pf):', 'def logpsi9(x, uc, ec, p, extra, pf, v9):').replace('y = push(y + extra, pf)', 'y = push(y + extra, pf); y = v9_push(y, v9)')
assert 'v9_push(y, v9)' in l; _gen.append(l)
s = _fn('sample').replace('def sample(', 'def sample9(').replace('C, pf, burn', 'C, pf, v9, burn').replace('C, pf)', 'C, pf, v9)')
s = s.replace('NPF', 'NO9').replace('logamp(', 'logamp9(').replace('energy_obs(', 'energy_obs9('); _gen.append(s)
s = _fn('sample_paired').replace('def sample_paired(', 'def sample_paired9(').replace('CA, pfA, PB, bcB, CB, pfB,', 'CA, pfA, vA, PB, bcB, CB, pfB, vB,')
s = s.replace('CA, pfA)', 'CA, pfA, vA)').replace('CB, pfB)', 'CB, pfB, vB)').replace('logamp(', 'logamp9(').replace('energy_obs(', 'energy_obs9(')
_gen.append(s)
for g_ in _gen: exec(g_, globals())


@njit(cache=False)
def logamp9(x, u, c, p, w, bb, a, bc, C, pf, v9):
    return logpsi9(x, u, c, p, nbf.displacement(x, bc), pf, v9)[1] + nj.correction(x, w, bb, a) + j3.value(x, C) + amp_value(x, v9)[0]


@njit(cache=False)
def energy_obs9(x, u, c, p, w, bb, a, bc, C, pf, v9):
    """E_loc per electron, [d log psi / d h, -2 U2(p_a), -2 M2, -2 U1(p_a), -2 M1], J3 orbit observables"""
    t, g, oh = kinetic9(x, u, c, p, bc, pf, v9); gg, ll, nobs = nj.corr_derivs(x, w, bb, a)
    J3, g3, l3, o3 = j3.derivs(x, C); gt = g + gg
    Eb = t + nbf.potential(x) / (L * N) - (ll + 2 * np.dot(g, gg) + np.dot(gg, gg)) / (2 * L * L * N)
    E = Eb - (l3 + 2 * np.dot(gt, g3) + np.dot(g3, g3)) / (2 * L * L * N)
    A, ga, la, O = amp_derivs(x, v9); gt2 = gt + g3
    E = E - (la + 2 * np.dot(gt2, ga) + np.dot(ga, ga)) / (2 * L * L * N)
    O[0] += oh[0]
    return E, O, o3
