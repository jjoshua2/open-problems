"""Sampling and two-step energies for pair x spin-Jastrow. python pjrun.py ..."""
import numpy as np, numba as nb, hc, pj, pj2, pj3

CLS = pj.jclasses()
BI = np.array([b[0] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64)
BJ = np.array([b[1] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64)

def host_EW(f, x, v):
    M, slot, lg, sg = pj2.build_M(f, x)
    return pj3.host_EW(M, slot, x, BI, BJ, CLS, v)

def logpsi_host(f, x, v):
    sg, lg = pj.slogdet(f, x)
    return lg + pj.jast(x, CLS, v), sg

def dressed_eloc(f, x, v, t, s, m, w):
    E, W = host_EW(f, x, v)
    u = E - m
    F0 = 1 - t * u + s * (W - w + u * u)
    tot = 0.0
    for b in range(len(BI)):
        i, j = int(BI[b]), int(BJ[b])
        if x[i] == x[j]:
            tot += 0.25
            continue
        M, slot, lg, sg = pj2.build_M(f, x)
        r = pj2.ratio_M(M, slot, x, i, j) * np.exp(pj3.djast(x, CLS, v, i, j))
        y = x.copy(); y[i] = -y[i]; y[j] = -y[j]
        Ey, Wy = host_EW(f, y, v)
        uy = Ey - m
        Fy = 1 - t * uy + s * (Wy - w + uy * uy)
        tot += -0.25 + 0.5 * r * Fy / F0
    return tot, F0

@nb.njit(cache=True)
def logdet_only(f, x):
    return pj.slogdet(f, x)

def sweep_host(f, x, v, lp, sg, nprop):
    N = len(x); acc = 0
    for _ in range(nprop):
        i = np.random.randint(N); j = np.random.randint(N)
        if x[i] == x[j]: continue
        y = x.copy(); y[i] = -y[i]; y[j] = -y[j]
        s2, l2 = pj.slogdet(f, y); l2 += pj.jast(y, CLS, v)
        if np.log(np.random.random()) < 2 * (l2 - lp):
            x[:] = y; lp = l2; sg = s2; acc += 1
    return lp, sg, acc / nprop

def sweep_dressed(f, x, v, t, s, m, w, cur, nprop):
    """cur = (log|psi|, F) of current x"""
    N = len(x); acc = 0
    lp, F = cur
    for _ in range(nprop):
        i = np.random.randint(N); j = np.random.randint(N)
        if x[i] == x[j]: continue
        y = x.copy(); y[i] = -y[i]; y[j] = -y[j]
        s2, l2 = pj.slogdet(f, y); l2 += pj.jast(y, CLS, v)
        Ey, Wy = host_EW(f, y, v); uy = Ey - m
        Fy = 1 - t * uy + s * (Wy - w + uy * uy)
        if Fy == 0: continue
        if np.log(np.random.random()) < 2 * ((l2 + np.log(abs(Fy))) - (lp + np.log(abs(F)))):
            x[:] = y; lp = l2; F = Fy; acc += 1
    return (lp, F), acc / nprop
