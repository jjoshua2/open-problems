# SPDX-License-Identifier: Apache-2.0
"""Recurrent three-wave (charge) backflow on the determinant coordinates, after the SJB + neural backflow of nbf.py, any N_up, N_dn, rs.

Port of the displacement of Codex's HEG2D-wave-backflow / HEG2D-geometry (jjoshua2/open-problems@4b63920, steps18/state.py, Apache-2.0):
  z <- z + grad F(z; p / S),  F(z; w) = sum_t w_t Re[rho_a rho_b rho_c],  w_t = FAC_t p[TID_t],  rho_k = N^-1/2 sum_i exp(i k.z_i),
repeated S times with shared coefficients p (WBF_S, default 18). Difference from Codex: there the whole wave function is evaluated at the
inverse map (psi_new(T(x)) = psi_base(x) e^C(x)); here T acts on the determinant (backflow) coordinates only, y_det = T(y_bf), so the
Jastrow factors stay at the physical positions and no inverse map is needed. The three-wave amplitude J3 (j3.py, J3_TABLE) sits on top.
Derivatives are exact: per step J <- (I + H) J, lap <- (I + H) lap + T, dy/dp <- (I + H) dy/dp + du/dp, with H the Hessian of F and
T_a = sum_bc d^3F/dz_a dz_b dz_c (J J^T)_bc evaluated in O(N K (2N) + K^2 (2N)) through V = sum_l E_l (k . J_l).
Table: WBF_TABLE=npz with VEC (K, 2) integer m, TRI (T, 3) wave indices (charge), TID (T,), FAC (T,), NP.
"""
import os
import numpy as np
from numba import njit, prange
import heg2d_sjb as e
from heg2d_sjb import *
import nbf, nj, j3

N = e.N; L = e.L; SQ = np.sqrt(N)
_T = np.load(os.environ['WBF_TABLE'])
WVEC = np.asarray(_T['VEC'], float); WKV = 2 * np.pi * WVEC; WK = len(WVEC)
WTRI = np.asarray(_T['TRI'], np.int64); WTID = np.asarray(_T['TID'], np.int64); WFAC = np.asarray(_T['FAC'], float); WNT = len(WTRI)
NPF = int(_T['NP']); S = int(os.environ.get('WBF_S', '18'))


@njit(cache=False)
def _phases(z):
    ph = z @ WKV.T; E = np.cos(ph) + 1j * np.sin(ph); rho = E.sum(0) / SQ
    return E, rho


@njit(cache=False)
def field(z, pf):
    """u = grad F(z; pf / S), (N, 2)"""
    E, rho = _phases(z); A = np.zeros(WK, np.complex128)
    for t in range(WNT):
        a = WTRI[t, 0]; b = WTRI[t, 1]; c = WTRI[t, 2]; w = WFAC[t] * pf[WTID[t]] / S
        A[a] += w * rho[b] * rho[c]; A[b] += w * rho[a] * rho[c]; A[c] += w * rho[a] * rho[b]
    u = np.zeros((N, 2))
    for j in range(N):
        for x in range(WK):
            v = (1j * E[j, x] * A[x]).real / SQ; u[j, 0] += v * WKV[x, 0]; u[j, 1] += v * WKV[x, 1]
    return u


@njit(cache=False)
def push(z, pf):
    for s in range(S): z = z + field(z, pf)
    return z


@njit(cache=False)
def step_derivs(z, J, lap, D, pf):
    n2 = 2 * N; E, rho = _phases(z)
    A = np.zeros(WK, np.complex128); M = np.zeros((WK, WK), np.complex128); Am = np.zeros((NPF, WK), np.complex128)
    for t in range(WNT):
        a = WTRI[t, 0]; b = WTRI[t, 1]; c = WTRI[t, 2]; f = WFAC[t] / S; w = f * pf[WTID[t]]
        A[a] += w * rho[b] * rho[c]; A[b] += w * rho[a] * rho[c]; A[c] += w * rho[a] * rho[b]
        m = WTID[t]; Am[m, a] += f * rho[b] * rho[c]; Am[m, b] += f * rho[a] * rho[c]; Am[m, c] += f * rho[a] * rho[b]
        M[a, b] += w * rho[c]; M[b, a] += w * rho[c]; M[a, c] += w * rho[b]; M[c, a] += w * rho[b]; M[b, c] += w * rho[a]; M[c, b] += w * rho[a]
    P0 = E * WKV[:, 0]; P1 = E * WKV[:, 1]                       # (N, K)
    u = np.zeros(n2); du = np.zeros((n2, NPF)); H = np.zeros((n2, n2))
    for j in range(N):
        for al in range(2):
            v = 0.; vm = np.zeros(NPF)
            for x in range(WK):
                ex = 1j * E[j, x] * WKV[x, al]; v += (ex * A[x]).real
                for m in range(NPF): vm[m] += (ex * Am[m, x]).real
            u[2 * j + al] = v / SQ; du[2 * j + al] = vm / SQ
    Pa = (P0, P1)
    for al in range(2):
        PM = Pa[al] @ M                                             # (N, K)
        for be in range(2):
            B = -(PM @ np.ascontiguousarray(Pa[be].T)).real / N                           # (N, N)
            for j in range(N):
                for l in range(N): H[2 * j + al, 2 * l + be] = B[j, l]
                dg = 0.
                for x in range(WK): dg += (WKV[x, al] * WKV[x, be] * E[j, x] * A[x]).real
                H[2 * j + al, 2 * j + be] -= dg / SQ
    # third-derivative contraction with G = J J^T
    Jc = J.astype(np.complex128)
    V = np.ascontiguousarray(P0.T) @ np.ascontiguousarray(Jc[0::2]) + np.ascontiguousarray(P1.T) @ np.ascontiguousarray(Jc[1::2])                          # (K, 2N)
    Q = V @ V.T; U = M @ V                                         # (K, K), (K, 2N)
    Z = np.zeros(WK, np.complex128)
    for t in range(WNT):
        a = WTRI[t, 0]; b = WTRI[t, 1]; c = WTRI[t, 2]; w = WFAC[t] * pf[WTID[t]] / S
        Z[a] += 2 * w * Q[b, c]; Z[b] += 2 * w * Q[a, c]; Z[c] += 2 * w * Q[a, b]
    q = np.zeros((N, WK)); r = np.zeros((N, WK), np.complex128)
    for j in range(N):
        Bj = WKV @ np.ascontiguousarray(J[2 * j:2 * j + 2])                               # (K, 2N)
        for x in range(WK):
            s2 = 0.; sr = 0j
            for nn in range(n2): s2 += Bj[x, nn] ** 2; sr += Bj[x, nn] * U[x, nn]
            q[j, x] = s2; r[j, x] = sr
    Sy = np.zeros(WK, np.complex128)
    for x in range(WK):
        for j in range(N): Sy[x] += E[j, x] * q[j, x]
    MS = M @ Sy; T = np.zeros(n2)
    for j in range(N):
        for x in range(WK):
            g = E[j, x] * (A[x] * q[j, x] / SQ + 2 * r[j, x] / N + MS[x] / N + Z[x] / (N * SQ))
            T[2 * j] += WKV[x, 0] * g.imag; T[2 * j + 1] += WKV[x, 1] * g.imag
    lap2 = lap + H @ lap + T; J2 = J + H @ J; D2 = D + H @ D + du
    return z + u.reshape(N, 2), J2, lap2, D2


@njit(cache=False)
def push_derivs(y, J, ly, pf):
    D = np.zeros((2 * N, NPF)); z = y.copy()
    for s in range(S): z, J, ly, D = step_derivs(z, J, ly, D, pf)
    return z, J, ly, D


@njit(cache=False)
def kinetic_wbf(x, u, c, p, bc, pf):
    """as nbf.kinetic_bf with the recurrent wave push on the determinant coordinates; also returns d log|det| / d pf"""
    y = x.copy(); J = np.eye(2 * N); ly = np.zeros(2 * N); gj = np.zeros(2 * N); lj = 0.
    for i in range(N):
        for j in range(i):
            dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]; dx -= np.rint(dx); dy -= np.rint(dy)
            rr = np.sqrt(dx * dx + dy * dy); t = 2 * rr
            if t >= 1.: continue
            s = pairs(i, j); _, up, upp = poly_d(u[s], t); eta, ep, epp = poly_d(c[s], t)
            d = np.array([dx, dy]); lj += 2 * (upp + up / rr)
            for a_ in range(2):
                qq = up * d[a_] / rr; gj[2 * i + a_] += qq; gj[2 * j + a_] -= qq; y[i, a_] += eta * d[a_]; y[j, a_] -= eta * d[a_]
                v = 2 * (epp + 3 * ep / rr) * d[a_]; ly[2 * i + a_] += v; ly[2 * j + a_] -= v
                for b in range(2):
                    v = ep * d[a_] * d[b] / rr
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
    delta, dJ, dl, bfv, bfh = nbf.bf_derivatives(x, bc)
    y += delta; J += dJ; ly += dl
    y, J, ly, Dp = push_derivs(y, J, ly, pf)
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
        inv = np.linalg.inv(mat); Dd = np.zeros((2, n, n))
        for a_ in range(2): Dd[a_] = dmat[a_] @ inv
        for i in range(n):
            for a_ in range(2):
                ii = 2 * (o + i) + a_; gy[ii] = Dd[a_, i, i]
                for j in range(n):
                    for b in range(2):
                        jj = 2 * (o + j) + b; v = -Dd[a_, i, j] * Dd[b, j, i]
                        if i == j:
                            for k in range(n): v += ddmat[a_, b, i, k] * inv[k, i]
                        H[ii, jj] = v
    gx = J.T @ gy + gj; lap = np.sum(H * (J @ J.T)) + np.dot(gy, ly) + lj
    return -0.5 * (lap + np.dot(gx, gx)) / (L * L * N), gx, gy @ Dp


@njit(cache=False)
def logpsi_wbf(x, uc, ec, p, extra, pf):
    y = x.copy(); Jv = 0.
    for i in range(N):
        for j in range(i):
            dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]; dx -= np.rint(dx); dy -= np.rint(dy)
            t = 2 * np.sqrt(dx * dx + dy * dy); s = pairs(i, j); uu = poly(uc[s], t); ee = poly(ec[s], t); Jv += uu
            y[i, 0] += ee * dx; y[j, 0] -= ee * dx; y[i, 1] += ee * dy; y[j, 1] -= ee * dy
    Jv += 0.5 * p[16] * np.sum((y - x) ** 2)
    for k in range(len(G)):
        re = 0.; im = 0.; rs = 0.; is_ = 0.
        for i in range(N):
            ph = x[i, 0] * G[k, 0] + x[i, 1] * G[k, 1]; co = np.cos(ph); si = np.sin(ph)
            re += co; im += si; rs += SPIN[i] * co; is_ += SPIN[i] * si
        Jv += p[SH[k]] * (re * re + im * im - N) + p[8 + SH[k]] * (rs * rs + is_ * is_ - N)
    y = push(y + extra, pf)
    sign = 1.
    for s in range(2):
        if NS_[s] == 0: continue
        sg, l = np.linalg.slogdet(slater(y, s)); sign *= sg; Jv += l
    return sign, Jv


@njit(cache=False)
def logamp(x, u, c, p, w, bb, a, bc, C, pf):
    return logpsi_wbf(x, u, c, p, nbf.displacement(x, bc), pf)[1] + nj.correction(x, w, bb, a) + j3.value(x, C)


@njit(cache=False)
def energy_obs(x, u, c, p, w, bb, a, bc, C, pf):
    """E_loc per electron, d log psi / d pf (NPF), J3 orbit observables"""
    t, g, of = kinetic_wbf(x, u, c, p, bc, pf); gg, ll, nobs = nj.corr_derivs(x, w, bb, a)
    J3, g3, l3, o3 = j3.derivs(x, C); gt = g + gg
    Eb = t + nbf.potential(x) / (L * N) - (ll + 2 * np.dot(g, gg) + np.dot(gg, gg)) / (2 * L * L * N)
    return Eb - (l3 + 2 * np.dot(gt, g3) + np.dot(g3, g3)) / (2 * L * L * N), of, o3


@njit(cache=False, parallel=True)
def sample(seeds, starts, P, bc, C, pf, burn, n, thin, step, adapt, swap_every):
    u, c, p, w, bb, a = P; nc = len(seeds)
    E = np.empty((nc, n)); OF = np.zeros((nc, n, NPF)); O3 = np.zeros((nc, n, j3.NO)); SP = np.empty((nc, n))
    acc = np.empty(nc); ends = starts.copy(); steps = np.empty(nc)
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = logamp(x, u, c, p, w, bb, a, bc, C, pf); ok = 0; burnok = 0; delta = step
        for k in range(burn + n * thin):
            if swap_every > 0 and NU > 0 and ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(NU); idn = NU + np.random.randint(ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = logamp(y, u, c, p, w, bb, a, bc, C, pf)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (N, 2))) % 1.; l1 = logamp(y, u, c, p, w, bb, a, bc, C, pf)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
                    else: ok += 1
            if adapt and k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin; E[ch, j], OF[ch, j], O3[ch, j] = energy_obs(x, u, c, p, w, bb, a, bc, C, pf); SP[ch, j] = j3.spin_power(x)
        ends[ch] = x; acc[ch] = ok / (n * thin); steps[ch] = delta
    return E, OF, O3, SP, acc, ends, steps


@njit(cache=False, parallel=True)
def sample_paired(seeds, starts, PA, bcA, CA, pfA, PB, bcB, CB, pfB, burn, n, thin, step, swap_every):
    uA, cA, pA, wA, bA, aA = PA; uB, cB, pB, wB, bB, aB = PB
    nc = len(seeds); EA = np.empty((nc, n)); EB = np.empty((nc, n)); LW = np.empty((nc, n)); SP = np.empty((nc, n))
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = logamp(x, uA, cA, pA, wA, bA, aA, bcA, CA, pfA); delta = step; burnok = 0
        for k in range(burn + n * thin):
            if swap_every > 0 and NU > 0 and ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(NU); idn = NU + np.random.randint(ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = logamp(y, uA, cA, pA, wA, bA, aA, bcA, CA, pfA)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (N, 2))) % 1.; l1 = logamp(y, uA, cA, pA, wA, bA, aA, bcA, CA, pfA)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
            if k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin
                EA[ch, j] = energy_obs(x, uA, cA, pA, wA, bA, aA, bcA, CA, pfA)[0]; EB[ch, j] = energy_obs(x, uB, cB, pB, wB, bB, aB, bcB, CB, pfB)[0]
                LW[ch, j] = 2 * (logamp(x, uB, cB, pB, wB, bB, aB, bcB, CB, pfB) - l); SP[ch, j] = j3.spin_power(x)
    return EA, EB, LW, SP
