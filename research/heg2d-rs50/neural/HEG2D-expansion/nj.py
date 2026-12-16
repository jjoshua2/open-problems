# SPDX-License-Identifier: Apache-2.0
"""Neural Jastrow on top of the extended SJB state (heg2d_sjb), for any closed-shell N_up, N_dn and rs.

Port of the smooth spin-resolved local-environment neural Jastrow of jjoshua2/open-problems
research/heg2d-rs50/neural/neural.py (branch heg2d-rs50-grouped; Apache-2.0), which was written for N = 26,
generalised here to any N_up, N_dn. log psi = log psi_SJB + sum_i a . tanh(W^T q_i + b), with q_i the 12 descriptors
(6 Gaussian radial features of s_ij = N (sin^2 pi dx + sin^2 pi dy) / pi^2, separately for parallel and antiparallel j).
The residual is positive and permutation-symmetric within each spin, so the nodes of the SJB state are unchanged.
Unit-cell coordinates x = r / L.
"""
import numpy as np
from numba import njit, prange
from heg2d_sjb import *
import heg2d_sjb as e

D = 12
CENTERS = np.array([.18, .55, 1.05, 1.8, 3., 5.]); WIDTHS = np.array([.23, .34, .50, .75, 1.1, 1.6])
I, J = np.triu_indices(N, 1); NP = len(I)
CH = ((I < NU) != (J < NU)).astype(np.int64) * 6


@njit(cache=False)
def kinetic_with_grad(x, u, c, p):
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
    return -0.5 * (lap + np.dot(gx, gx)) / (L * L * N), gx


@njit(cache=False)
def descriptors(x):
    q = np.zeros((N, D))
    for k in range(NP):
        i = I[k]; j = J[k]; ch = CH[k]; dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]
        s = N * (np.sin(np.pi * dx) ** 2 + np.sin(np.pi * dy) ** 2) / np.pi ** 2
        for z in range(6):
            f = .5 * np.exp(-.5 * ((s - CENTERS[z]) / WIDTHS[z]) ** 2); q[i, ch + z] += f; q[j, ch + z] += f
    return q


@njit(cache=False)
def correction(x, w, bb, a):
    q = descriptors(x)
    return np.sum(np.tanh(q @ w + bb) @ a)


@njit(cache=False)
def corr_derivs(x, w, bb, a):
    H = len(a); q = np.zeros((N, D)); dqx = np.zeros((NP, D)); dqy = np.zeros((NP, D)); dql = np.zeros((NP, D))
    for k in range(NP):
        i = I[k]; j = J[k]; ch = CH[k]; dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]
        s = N * (np.sin(np.pi * dx) ** 2 + np.sin(np.pi * dy) ** 2) / np.pi ** 2
        sx = N * np.sin(2 * np.pi * dx) / np.pi; sy = N * np.sin(2 * np.pi * dy) / np.pi
        sl = 2 * N * (np.cos(2 * np.pi * dx) + np.cos(2 * np.pi * dy)); ss = sx * sx + sy * sy
        for z in range(6):
            v = (s - CENTERS[z]) / WIDTHS[z]; f = .5 * np.exp(-.5 * v * v); fp = -v * f / WIDTHS[z]; fpp = (v * v - 1) * f / WIDTHS[z] ** 2
            q[i, ch + z] += f; q[j, ch + z] += f; dqx[k, ch + z] = fp * sx; dqy[k, ch + z] = fp * sy; dql[k, ch + z] = fpp * ss + fp * sl
    h = np.tanh(q @ w + bb); hp = (1 - h * h) * a; hpp = -2 * h * hp
    zx = dqx @ w; zy = dqy @ w; zl = dql @ w
    selfx = np.zeros((N, H)); selfy = np.zeros((N, H)); other2 = np.zeros((N, H)); grad = np.zeros((N, 2)); lap = 0.
    for k in range(NP):
        i = I[k]; j = J[k]
        for z in range(H):
            gx = zx[k, z]; gy = zy[k, z]; g2 = gx * gx + gy * gy
            selfx[i, z] += gx; selfx[j, z] -= gx; selfy[i, z] += gy; selfy[j, z] -= gy; other2[i, z] += g2; other2[j, z] += g2
            hsum = hp[i, z] + hp[j, z]; gx *= hsum; gy *= hsum
            grad[i, 0] += gx; grad[j, 0] -= gx; grad[i, 1] += gy; grad[j, 1] -= gy; lap += 2 * hsum * zl[k, z]
    lap += np.sum(hpp * (selfx * selfx + selfy * selfy + other2))
    obs = np.concatenate((np.sum(h, axis=0), np.sum(hp, axis=0), (q.T @ hp).ravel()))
    return grad.ravel(), lap, obs


@njit(cache=False)
def logamp(x, u, c, p, w, bb, a):
    return logpsi(x, u, c, p)[1] + correction(x, w, bb, a)


@njit(cache=False)
def energy_obs(x, u, c, p, w, bb, a):
    t, g = kinetic_with_grad(x, u, c, p); gg, ll, obs = corr_derivs(x, w, bb, a)
    E = t + potential(x) / (L * N) - (ll + 2 * np.dot(g, gg) + np.dot(gg, gg)) / (2 * L * L * N)
    return E, obs


@njit(cache=False, parallel=True)
def sample(seeds, starts, u, c, p, w, bb, a, burn, n, thin, step, adapt, swap_every):
    """Metropolis with Gaussian all-electron moves; every swap_every steps (0 = never) a proposal exchanging an
    up and a down electron (its own inverse, so the plain density ratio applies)."""
    H = len(a); E = np.empty((len(seeds), n)); O = np.empty((len(seeds), n, (D + 2) * H)); acc = np.empty(len(seeds))
    ends = starts.copy(); steps = np.empty(len(seeds))
    for ch in prange(len(seeds)):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = logamp(x, u, c, p, w, bb, a); ok = 0; burnok = 0; delta = step
        for k in range(burn + n * thin):
            if swap_every > 0 and NU > 0 and ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(NU); idn = NU + np.random.randint(ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = logamp(y, u, c, p, w, bb, a)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (N, 2))) % 1.; l1 = logamp(y, u, c, p, w, bb, a)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
                    else: ok += 1
            if adapt and k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin; E[ch, j], O[ch, j] = energy_obs(x, u, c, p, w, bb, a)
        ends[ch] = x; acc[ch] = ok / (n * thin); steps[ch] = delta
    return E, O, acc, ends, steps
