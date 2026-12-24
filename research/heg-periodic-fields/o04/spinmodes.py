"""O-04 part 2: energy cost of constraining individual low-q spin modes.
Tilt family log|psi_lam| = log|psi| + lam * A_g,  A_g = |rho_s(g)|^2 / N^2 (extensive-normalized spin structure of mode g, both +-g).
Reweighting identity:  E(lam) = <e^{2u}(E_L + K|grad u|^2)> / <e^{2u}>, u = lam A.
Reports E(lam), <A>(lam), and the curvature kappa = d^2 E / d<A>^2 at lam=0 (per electron, muHa/e), with chain jackknife errors.
Also the quadratic-response estimate from covariances."""
import env, sys, json
from pathlib import Path
import numpy as np
import cell128 as c
from cell128 import *

def modes_for(n, nmodes):
    B = fc.B if n == 128 else 2 * np.pi * np.linalg.inv((8 * fc.a).T)
    g, q, v = fc.modes(B)
    o = np.argsort(q, kind='stable')
    return B, g[o[:nmodes]], q[o[:nmodes]]

def observables(x, B, G, n):
    """x: (M,n,2). returns A (M,nm), grad A (M,nm,n,2), lap A (M,nm)."""
    M = len(x); nm = len(G)
    sig = np.where(np.arange(n) < n // 2, 1., -1.)
    A = np.empty((M, nm)); GA = np.empty((M, nm, n, 2)); LA = np.empty((M, nm))
    for a, gi in enumerate(G):
        k = gi @ B
        ph = x @ k                      # (M,n)
        cs = np.cos(ph) * sig; sn = np.sin(ph) * sig
        C = cs.sum(1); S = sn.sum(1)
        A[:, a] = (C ** 2 + S ** 2) / n ** 2
        # dA/dx_j = 2 sig_j/N^2 [ -C sin(ph_j) + S cos(ph_j) ] k
        d = 2 * sig / n ** 2 * (-C[:, None] * np.sin(ph) + S[:, None] * np.cos(ph))   # (M,n)
        GA[:, a] = d[:, :, None] * k
        # laplacian: d^2 A / dx_j^2 summed
        k2 = k @ k
        # derivative wrt x_j of bracket: d/dx_j of (-C sin + S cos): dC/dx_j = -sig_j sin k, dS/dx_j = sig_j cos k
        # = sig_j sin^2 + sig_j cos^2 - C cos - S sin = sig_j - C cos - S sin ; times k component; plus j affects C,S
        lap = 2 * sig / n ** 2 * (sig[None, :] - C[:, None] * np.cos(ph) - S[:, None] * np.sin(ph)) * k2
        # plus the j-dependence through? already included. each coordinate component: gradient component b has derivative factor k_b, sum_b k_b^2 = k2.
        LA[:, a] = lap.sum(1)
    return A, GA, LA

def chain_stats(vals_by_chain):
    pass

def analyse(y, n, r, nmodes=4, lams=(-0.6, -0.3, -0.15, 0.15, 0.3, 0.6), grad=None):
    B, G, q = modes_for(n, nmodes)
    nch, ns = y.shape[:2]
    x = y[:, :, 7:].reshape(-1, n, 2)
    E = y[:, :, 5].reshape(-1)
    logr = y[:, :, 0].reshape(-1)
    gpsi = y[:, :, 3:3 + 2 * n].reshape(-1, n, 2) if grad is None else grad
    A, GA, LA = observables(x, B, G, n)
    K = 5e5 / (n * r ** 2)
    out = dict(modes=[g.tolist() for g in G], q=[float(v) for v in q], qrs=[float(v * r) for v in q], rows={})
    # normalize A by its std so lambda is comparable: use A/std
    for a in range(len(G)):
        sd = A[:, a].std()
        Aa = A[:, a] / sd; GAa = GA[:, a] / sd; LAa = LA[:, a] / sd
        res = dict(sd=float(sd), mean=float(A[:, a].mean()), scan=[])
        chains = np.arange(len(E)) // ns
        def stats(lam, idx):
            u = lam * Aa[idx]
            lw = 2 * u; lw = lw - lw.max()
            w = np.exp(lw)
            gdot = np.einsum('mij,mij->m', gpsi[idx], GAa[idx])
            EL = E[idx] - K * (lam * LAa[idx] + 2 * lam * gdot + lam ** 2 * np.sum(GAa[idx] ** 2, axis=(1, 2)))
            return (w * EL).sum() / w.sum(), (w * Aa[idx]).sum() / w.sum(), w.sum() ** 2 / (w ** 2).sum() / len(w)
        allidx = np.arange(len(E))
        scan = []
        for lam in lams:
            e, mA, ess = stats(lam, allidx)
            scan.append(dict(lam=lam, E=float(e), A=float(mA), ess=float(ess)))
        res['scan'] = scan
        # curvature at lam=0: E(lam) = E0 + 2 lam cov(A, E_L) - K lam <lap A + 2 grad psi . grad A> + O(lam^2)...
        # use finite difference of E and <A> along lambda with jackknife over chains
        def deriv(idx):
            h = 0.05
            ep, mp, _ = stats(h, idx); em, mm, _ = stats(-h, idx); e0, m0, _ = stats(0., idx)
            dEdl = (ep - em) / (2 * h); dAdl = (mp - mm) / (2 * h)
            d2Edl = (ep + em - 2 * e0) / h ** 2
            # second derivative of <A>:
            d2Adl = (mp + mm - 2 * m0) / h ** 2
            # d2E/dA^2 = (E'' A' - E' A'') / A'^3
            curv = (d2Edl * dAdl - dEdl * d2Adl) / dAdl ** 3
            return dEdl, dAdl, curv
        d0 = deriv(allidx)
        jk = []
        for cc in range(nch):
            idx = np.flatnonzero(chains != cc)
            jk.append(deriv(idx))
        jk = np.array(jk)
        se = jk.std(0, ddof=1) * np.sqrt(nch - 1)
        res.update(dEdlam=[float(d0[0]), float(se[0])], dAdlam=[float(d0[1]), float(se[1])], curvature=[float(d0[2]), float(se[2])],
                   slope_dEdA=[float(d0[0] / d0[1]), float(se[0] / abs(d0[1]))])
        out['rows'][str(a)] = res
    return out

if __name__ == '__main__':
    pass
