"""E_L and W of a Marshall-signed pair state times a spin Jastrow, with ratios after one exchange from the block matrix (pair.cpp elx)."""
import numpy as np, numba as nb
from pj2 import build_M

@nb.njit(cache=True)
def djast(x, cls, v, i, j):
    N = x.shape[0]; d = 0.0
    for k in range(N):
        if k == i or k == j: continue
        d -= 2.0 * v[cls[i, k]] * x[i] * x[k]
        d -= 2.0 * v[cls[j, k]] * x[j] * x[k]
    return d

@nb.njit(cache=True)
def ratio_after(M, slot, spin, i, j, p, q):
    """pair ratio (Marshall) of exchanging p and q in the configuration obtained by exchanging up i and down j of spin.
    spin is the ORIGINAL spin array. Returns the ratio psi(y with p,q exchanged)/psi(y)."""
    N = M.shape[0]
    mj = 2 * slot[j]; ci = 2 * slot[i]
    q0 = M[mj, ci]; q1 = M[mj, ci + 1]; q2 = M[mj + 1, ci]; q3 = M[mj + 1, ci + 1]
    det = q0 * q3 - q1 * q2; d = 1.0 / det
    i0 = q3 * d; i1 = -q1 * d; i2 = -q2 * d; i3 = q0 * d
    sp = -1 if p == i else (1 if p == j else spin[p])
    sq = -1 if q == i else (1 if q == j else spin[q])
    if sp == sq:
        return 0.0, False
    if sp < 0:
        p, q = q, p
    if p == j and q == i:
        e = d
    elif q == i:
        g0 = M[mj, 2 * slot[p]]; g1 = M[mj, 2 * slot[p] + 1]; g2 = M[mj + 1, 2 * slot[p]]; g3 = M[mj + 1, 2 * slot[p] + 1]
        e = -(g0 * g3 - g1 * g2) * d
    elif p == j:
        h0 = M[2 * slot[q], ci]; h1 = M[2 * slot[q], ci + 1]; h2 = M[2 * slot[q] + 1, ci]; h3 = M[2 * slot[q] + 1, ci + 1]
        e = -(h0 * h3 - h1 * h2) * d
    else:
        bq = 2 * slot[q]; cp = 2 * slot[p]
        h0 = M[bq, ci]; h1 = M[bq, ci + 1]; h2 = M[bq + 1, ci]; h3 = M[bq + 1, ci + 1]
        g0 = M[mj, cp]; g1 = M[mj, cp + 1]; g2 = M[mj + 1, cp]; g3 = M[mj + 1, cp + 1]
        a0 = h0 * i0 + h1 * i2; a1 = h0 * i1 + h1 * i3
        b0 = h2 * i0 + h3 * i2; b1 = h2 * i1 + h3 * i3
        e0 = M[bq, cp] - a0 * g0 - a1 * g2
        e1 = M[bq, cp + 1] - a0 * g1 - a1 * g3
        e2 = M[bq + 1, cp] - b0 * g0 - b1 * g2
        e3 = M[bq + 1, cp + 1] - b0 * g1 - b1 * g3
        e = e0 * e3 - e1 * e2
    return e, True

@nb.njit(cache=True)
def ratio_here(M, slot, spin, p, q):
    if spin[p] < 0:
        p, q = q, p
    r0 = 2 * slot[q]; c0 = 2 * slot[p]
    return -(M[r0, c0] * M[r0 + 1, c0 + 1] - M[r0, c0 + 1] * M[r0 + 1, c0])

@nb.njit(cache=True)
def host_EW(M, slot, x, bi, bj, cls, v):
    """E and W of the host at x"""
    nb_ = bi.shape[0]; N = x.shape[0]
    E = 0.0
    hs = np.zeros(nb_); act = np.zeros(nb_, np.int64); na = 0
    for b in range(nb_):
        i = bi[b]; j = bj[b]
        if x[i] == x[j]:
            E += 0.25
        else:
            r = ratio_here(M, slot, x, i, j) * np.exp(djast(x, cls, v, i, j))
            h = 0.5 * r
            E += -0.25 + h
            hs[b] = h; act[na] = b; na += 1
    W = 0.0
    y = x.copy()
    for a in range(na):
        b = act[a]; i = bi[b]; j = bj[b]
        # orient so i is up
        if x[i] < 0:
            i, j = j, i
        y[:] = x; y[i] = -1; y[j] = 1
        Ey = 0.0
        for l in range(nb_):
            p = bi[l]; q = bj[l]
            sp = -1 if p == i else (1 if p == j else x[p])
            sq = -1 if q == i else (1 if q == j else x[q])
            if sp == sq:
                Ey += 0.25
            else:
                e, ok = ratio_after(M, slot, x, i, j, p, q)
                Ey += -0.25 - 0.5 * e * np.exp(djast(y, cls, v, p, q))
        W += hs[b] * (Ey - E)
    return E, W

@nb.njit(cache=True)
def psi_eloc(M, slot, x, bi, bj, cls, v, t, s, m, w):
    """local energy of Psi = psi (1 - t (E-m) + s (W-w + (E-m)^2))"""
    E, W = host_EW(M, slot, x, bi, bj, cls, v)
    u = E - m
    F0 = 1 - t * u + s * (W - w + u * u)
    nb_ = bi.shape[0]
    tot = 0.0
    y = x.copy()
    for b in range(nb_):
        i = bi[b]; j = bj[b]
        if x[i] == x[j]:
            tot += 0.25
            continue
        r = ratio_here(M, slot, x, i, j) * np.exp(djast(x, cls, v, i, j))
        ii, jj = i, j
        if x[ii] < 0:
            ii, jj = jj, ii
        y[:] = x; y[ii] = -1; y[jj] = 1
        # E and W at y, using ratios after the exchange (i up, j down) from x
        Ey = 0.0
        hs = np.zeros(nb_); act = np.zeros(nb_, np.int64); na = 0
        for l in range(nb_):
            p = bi[l]; q = bj[l]
            sp = -1 if p == ii else (1 if p == jj else x[p])
            sq = -1 if q == ii else (1 if q == jj else x[q])
            if sp == sq:
                Ey += 0.25
            else:
                e, ok = ratio_after(M, slot, x, ii, jj, p, q)
                h = 0.5 * e * np.exp(djast(y, cls, v, p, q))
                Ey += -0.25 + h
                hs[l] = h; act[na] = l; na += 1
        Wy = 0.0
        zz = y.copy()
        for a in range(na):
            l = act[a]; p = bi[l]; q = bj[l]
            # spins of y
            pp, qq = p, q
            if y[pp] < 0:
                pp, qq = qq, pp
            zz[:] = y; zz[pp] = -1; zz[qq] = 1
            Ez = 0.0
            for c in range(nb_):
                a1 = bi[c]; a2 = bj[c]
                s1 = -1 if a1 == pp else (1 if a1 == qq else y[a1])
                s2 = -1 if a2 == pp else (1 if a2 == qq else y[a2])
                if s1 == s2:
                    Ez += 0.25
                else:
                    # ratio at z = y with pp,qq exchanged. z is two exchanges from x, so ratio_after from y's M is unavailable.
                    Ez += 0.0
            Wy += 0.0
        tot += -0.25 + 0.5 * r
    return E, W, F0
