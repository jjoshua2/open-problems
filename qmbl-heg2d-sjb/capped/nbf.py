# SPDX-License-Identifier: Apache-2.0
"""Fixed-feature neural backflow on top of the SJB state with neural Jastrow (nj.py), any N_up, N_dn, rs.

Port of research/heg2d-rs50/neural/bf_features.py, nodebase.py and train_backflow.py (jjoshua2/open-problems, Apache-2.0;
written there for N = 26, the PR #15 state): an equivariant displacement y_i += sum_z g_iz v_iz added to the backflow
coordinates of the determinants only, with v_iz = sum_j exp(-beta_z s_ij) sin(2 pi d_ij) / (2 pi) in 3 radial channels for parallel
and 3 for antiparallel j (6 vector channels), gated by g_iz = sum_m bc[z, m] h_im, h_i = (1, tanh(W^T q_i + B)) with q_i the 12 neural
Jastrow descriptors and a fixed random projection W (12 x 8), B (8) from seed 637881. Trainable: the 6 x 9 = 54 readout coefficients bc.
The SJB displacement Jastrow 0.5 w |F|^2 keeps the SJB backflow F only, as in the original.
"""
import numpy as np
from numba import njit, prange
from heg2d_sjb import *
import heg2d_sjb as e
import nj

C = 6; HH = 9; A2 = 2 * N
BETA = np.array([.35, 1., 2.8])
_rng = np.random.default_rng(637881)
WP = _rng.normal(0, .7 / np.sqrt(12), (12, HH - 1)); BP = _rng.normal(0, .5, HH - 1)
I = nj.I; J_ = nj.J; NP = nj.NP; CH = nj.CH; CENTERS = nj.CENTERS; WIDTHS = nj.WIDTHS


@njit(cache=False)
def bf_features(x):
    q = nj.descriptors(x); v = np.zeros((N, C, 2))
    for k in range(NP):
        i = I[k]; j = J_[k]; ch = CH[k] // 2; dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]
        s = N * (np.sin(np.pi * dx) ** 2 + np.sin(np.pi * dy) ** 2) / np.pi ** 2; ux = np.sin(2 * np.pi * dx) / (2 * np.pi); uy = np.sin(2 * np.pi * dy) / (2 * np.pi)
        for z in range(3):
            f = np.exp(-BETA[z] * s); v[i, ch + z, 0] += f * ux; v[j, ch + z, 0] -= f * ux; v[i, ch + z, 1] += f * uy; v[j, ch + z, 1] -= f * uy
    h = np.ones((N, HH)); h[:, 1:] = np.tanh(q @ WP + BP)
    return v, h


@njit(cache=False)
def displacement(x, bc):
    v, h = bf_features(x); g = h @ bc.T; out = np.zeros((N, 2))
    for i in range(N):
        for z in range(C):
            out[i, 0] += g[i, z] * v[i, z, 0]; out[i, 1] += g[i, z] * v[i, z, 1]
    return out


@njit(cache=False)
def bf_derivatives(x, bc):
    q = np.zeros((N, 12)); qj = np.zeros((N, 12, A2)); ql = np.zeros((N, 12)); v = np.zeros((N, C, 2)); vj = np.zeros((N, C, 2, A2)); vl = np.zeros((N, C, 2))
    for k in range(NP):
        i = I[k]; j = J_[k]; ch = CH[k]; dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]; s = N * (np.sin(np.pi * dx) ** 2 + np.sin(np.pi * dy) ** 2) / np.pi ** 2
        co = np.array([np.cos(2 * np.pi * dx), np.cos(2 * np.pi * dy)]); si = np.array([np.sin(2 * np.pi * dx), np.sin(2 * np.pi * dy)])
        sg = N * si / np.pi; sl = 2 * N * co.sum(); ss = np.dot(sg, sg); uv = si / (2 * np.pi)
        for z in range(6):
            r = (s - CENTERS[z]) / WIDTHS[z]; f = .5 * np.exp(-.5 * r * r); fp = -r * f / WIDTHS[z]; fpp = (r * r - 1) * f / WIDTHS[z] ** 2; d = ch + z
            q[i, d] += f; q[j, d] += f; lap = 2 * (fpp * ss + fp * sl); ql[i, d] += lap; ql[j, d] += lap
            for a in range(2):
                g = fp * sg[a]; qj[i, d, 2 * i + a] += g; qj[i, d, 2 * j + a] -= g; qj[j, d, 2 * i + a] += g; qj[j, d, 2 * j + a] -= g
        for z in range(3):
            d = ch // 2 + z; beta = BETA[z]; f = np.exp(-beta * s); fp = -beta * f; fpp = beta * beta * f
            for a in range(2):
                fv = f * uv[a]; v[i, d, a] += fv; v[j, d, a] -= fv
                lap = 2 * ((fpp * ss + fp * sl) * uv[a] + 2 * fp * sg[a] * co[a] - f * (2 * np.pi) ** 2 * uv[a]); vl[i, d, a] += lap; vl[j, d, a] -= lap
                for k2 in range(2):
                    g = fp * sg[k2] * uv[a] + (f * co[a] if k2 == a else 0.)
                    vj[i, d, a, 2 * i + k2] += g; vj[i, d, a, 2 * j + k2] -= g; vj[j, d, a, 2 * i + k2] -= g; vj[j, d, a, 2 * j + k2] += g
    h = np.ones((N, HH)); h[:, 1:] = np.tanh(q @ WP + BP); out = np.zeros((N, 2)); Jm = np.zeros((A2, A2)); lapv = np.zeros(A2)
    for i in range(N):
        dj = WP.T @ qj[i]; dl = ql[i] @ WP; hj = np.zeros((HH, A2)); hl = np.zeros(HH)
        for m in range(1, HH):
            t = h[i, m]; hp = 1 - t * t; hj[m] = hp * dj[m - 1]; hl[m] = hp * (dl[m - 1] - 2 * t * np.dot(dj[m - 1], dj[m - 1]))
        g = bc @ h[i]; gj = bc @ hj; gl = bc @ hl
        for z in range(C):
            for a in range(2):
                k = 2 * i + a; out[i, a] += g[z] * v[i, z, a]; Jm[k] += g[z] * vj[i, z, a] + v[i, z, a] * gj[z]
                lapv[k] += g[z] * vl[i, z, a] + v[i, z, a] * gl[z] + 2 * np.dot(vj[i, z, a], gj[z])
    return out, Jm, lapv, v, h


@njit(cache=False)
def parameter_obs(v, h, gy):
    o = np.zeros((C, HH))
    for i in range(N):
        for c in range(C):
            dot = gy[2 * i] * v[i, c, 0] + gy[2 * i + 1] * v[i, c, 1]
            for m in range(HH): o[c, m] += dot * h[i, m]
    return o.ravel()


@njit(cache=False)
def kinetic_bf(x, u, c, p, bc):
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
    delta, dJ, dl, bfv, bfh = bf_derivatives(x, bc)
    y += delta; J += dJ; ly += dl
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
    return -0.5 * (lap + np.dot(gx, gx)) / (L * L * N), gx, gy, bfv, bfh


@njit(cache=False)
def logpsi_bf(x, uc, ec, p, extra):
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
    y = y + extra
    sign = 1.
    for s in range(2):
        if NS_[s] == 0: continue
        sg, l = np.linalg.slogdet(slater(y, s)); sign *= sg; J += l
    return sign, J


@njit(cache=False)
def logamp(x, u, c, p, w, bb, a, bc):
    return logpsi_bf(x, u, c, p, displacement(x, bc))[1] + nj.correction(x, w, bb, a)


@njit(cache=False)
def energy_obs(x, u, c, p, w, bb, a, bc):
    t, g, gy, v, h = kinetic_bf(x, u, c, p, bc); gg, ll, nobs = nj.corr_derivs(x, w, bb, a)
    E = t + potential(x) / (L * N) - (ll + 2 * np.dot(g, gg) + np.dot(gg, gg)) / (2 * L * L * N)
    return E, parameter_obs(v, h, gy), nobs


@njit(cache=False, parallel=True)
def sample(seeds, starts, u, c, p, w, bb, a, bc, burn, n, thin, step, adapt, swap_every):
    H = len(a); nc = len(seeds); E = np.empty((nc, n)); O = np.empty((nc, n, C * HH)); ON = np.empty((nc, n, (nj.D + 2) * H))
    acc = np.empty(nc); ends = starts.copy(); steps = np.empty(nc)
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = logamp(x, u, c, p, w, bb, a, bc); ok = 0; burnok = 0; delta = step
        for k in range(burn + n * thin):
            if swap_every > 0 and NU > 0 and ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(NU); idn = NU + np.random.randint(ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = logamp(y, u, c, p, w, bb, a, bc)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (N, 2))) % 1.; l1 = logamp(y, u, c, p, w, bb, a, bc)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
                    else: ok += 1
            if adapt and k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin; E[ch, j], O[ch, j], ON[ch, j] = energy_obs(x, u, c, p, w, bb, a, bc)
        ends[ch] = x; acc[ch] = ok / (n * thin); steps[ch] = delta
    return E, O, ON, acc, ends, steps


@njit(cache=False, parallel=True)
def sample_paired(seeds, starts, A, bcA, B, bcB, burn, n, thin, step, swap_every):
    uA, cA, pA, wA, bA, aA = A; uB, cB, pB, wB, bB, aB = B
    nc = len(seeds); EA = np.empty((nc, n)); EB = np.empty((nc, n)); LW = np.empty((nc, n))
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = logamp(x, uA, cA, pA, wA, bA, aA, bcA); delta = step; burnok = 0
        for k in range(burn + n * thin):
            if swap_every > 0 and NU > 0 and ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(NU); idn = NU + np.random.randint(ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = logamp(y, uA, cA, pA, wA, bA, aA, bcA)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (N, 2))) % 1.; l1 = logamp(y, uA, cA, pA, wA, bA, aA, bcA)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
            if k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin
                EA[ch, j], _, _ = energy_obs(x, uA, cA, pA, wA, bA, aA, bcA); EB[ch, j], _, _ = energy_obs(x, uB, cB, pB, wB, bB, aB, bcB)
                LW[ch, j] = 2 * (logamp(x, uB, cB, pB, wB, bB, aB, bcB) - l)
    return EA, EB, LW
