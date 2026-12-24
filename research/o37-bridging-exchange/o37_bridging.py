"""O-37 (Muse): bridging intermediate distributions for pinned-crystal spin exchange.

Own-code toy model. 12 sites on a ring (spacing 1), 6 up + 6 down electrons.
State A: up orbitals centred on even sites, down on odd sites.
State B: first k up/down pairs swapped (k=1 pair, k=2 four-site, k=3, k=5 near-row).
Orbitals are Gaussians of width sigma; each spin block is a Slater determinant.
Exact overlap from orbital-overlap determinants.

Estimators of O = <A|B> at matched sample budget, sampling x from a guide q:
  direct   q = product Gaussians at A's centres (t=0)
  midpoint q = product Gaussians at interpolated centres t=1/2
  mixture  q = mean over t in {0,.25,.5,.75,1} of product Gaussians at c(t)
O_hat = mean[ psi_A(x) psi_B(x) / q(x) ], psi normalised analytically.

Part 2: off-diagonal K = <A|H|B> with H = kinetic + pinning + soft repulsion,
local energies by finite-difference Laplacian, midpoint guide; exchange coupling
J = (K - O*E0)/(1-O^2). Hermiticity check K via E_L,A vs E_L,B.

Unresolved tagging (M's rule): |estimate| < 2 SE  ->  "unresolved (Muse)".
"""
import json, math, itertools
import numpy as np
PERMS = np.array(list(itertools.permutations(range(6))))

L = 12.0
M = 6
N = 12
NB = 64          # batches
BS = 1024        # batch size, part 1
BS2 = 512        # batch size, part 2


def centers(k):
    upA = np.arange(0, 12, 2, dtype=float)
    dnA = np.arange(1, 12, 2, dtype=float)
    upB, dnB = upA.copy(), dnA.copy()
    for j in range(k):
        upB[j] = upA[j] + 1.0
        dnB[j] = dnA[j] - 1.0
    return upA, dnA, upB, dnB


def mic(d):
    return (d + L / 2) % L - L / 2


def smat(c1, c2, sig):
    d = mic(c1[:, None] - c2[None, :])
    return np.exp(-d * d / (8 * sig * sig))


def exact_O(k, sig):
    upA, dnA, upB, dnB = centers(k)
    out = 1.0
    for a, b in [(upA, upB), (dnA, dnB)]:
        out *= np.linalg.det(smat(a, b, sig)) / math.sqrt(
            np.linalg.det(smat(a, a, sig)) * np.linalg.det(smat(b, b, sig)))
    return out


class State:
    def __init__(self, up_c, dn_c, sig):
        self.up_c, self.dn_c, self.sig = up_c, dn_c, sig
        self.lognorm = 0.0
        for c in (up_c, dn_c):
            self.lognorm += -0.5 * math.log(math.factorial(M) * np.linalg.det(smat(c, c, sig)))
        self.lognorm += N * (-0.25 * math.log(2 * math.pi * sig * sig))

    def logpsi(self, x):
        """x: (n,12) up coords then down coords. Returns sign, log|psi_norm|."""
        sig = self.sig
        sign = np.ones(len(x))
        logabs = np.full(len(x), self.lognorm)
        for coords, c in [(x[:, :M], self.up_c), (x[:, M:], self.dn_c)]:
            d = mic(coords[:, None, :] - c[None, :, None])   # (n, orbital, electron)
            mat = np.exp(-d * d / (4 * sig * sig))
            s, ld = np.linalg.slogdet(mat)
            sign *= s
            logabs += ld
        return sign, logabs


def guide_centers(k, t):
    upA, dnA, upB, dnB = centers(k)
    return np.concatenate([(1 - t) * upA + t * upB, (1 - t) * dnA + t * dnB])


def _perm(G):
    """Permanent of batched matrices G (n,m,m), Ryser with row scaling."""
    n, m, _ = G.shape
    r = G.max(axis=2, keepdims=True)
    Gs = G / r
    total = np.zeros(n)
    for mask in range(1, 1 << m):
        cols = [j for j in range(m) if mask >> j & 1]
        term = np.prod(Gs[:, :, cols].sum(axis=2), axis=1)
        total += ((-1) ** (m - len(cols))) * term
    return total * np.prod(r[:, :, 0], axis=1)


def log_q(x, c, sig):
    """Log of symmetrised guide density: per spin block, (1/m!) sum over
    assignments of electrons to guide centres of the product Gaussian.
    An unsymmetrised guide misses (m!)^2 assignment sectors and biases
    every estimator down by that factor (caught against exact O, v1)."""
    out = np.zeros(len(x))
    for coords, cc in [(x[:, :M], c[:M]), (x[:, M:], c[M:])]:
        d = mic(coords[:, None, :] - cc[None, :, None])
        G = np.exp(-d * d / (2 * sig * sig)) / (math.sqrt(2 * math.pi) * sig)
        p = _perm(G)
        lp = np.empty(len(x))
        good = p > 0
        lp[good] = np.log(p[good])
        if (~good).any():  # Ryser cancellation: log-sum-exp over permutations
            logG = -d[~good] ** 2 / (2 * sig * sig) - 0.5 * math.log(2 * math.pi * sig * sig)
            vals = logG[:, PERMS, np.arange(M)].sum(axis=2)
            mx = vals.max(axis=1)
            lp[~good] = mx + np.log(np.exp(vals - mx[:, None]).sum(axis=1))
        out += lp - math.log(math.factorial(M))
    return out


def sample_guide(rng, c, sig, n):
    """Sample ordered coordinates from the symmetrised guide at centres c:
    random assignment of centres to electron labels, then Gaussian noise."""
    x = np.empty((n, N))
    for sl in (slice(0, M), slice(M, N)):
        perm = np.argsort(rng.random((n, M)), axis=1)
        x[:, sl] = c[sl][perm] + sig * rng.normal(size=(n, M))
    return x


def batch_stats(batch_means):
    bm = np.array(batch_means)
    return float(bm.mean()), float(bm.std(ddof=1) / math.sqrt(len(bm)))


def overlap_part():
    rows = []
    for sig in (0.25, 0.18, 0.12):
        for k in (1, 2, 3, 5):
            upA, dnA, upB, dnB = centers(k)
            A, B = State(upA, dnA, sig), State(upB, dnB, sig)
            Oex = exact_O(k, sig)
            guides = {"direct": [0.0], "midpoint": [0.5],
                      "mixture5": [0.0, 0.25, 0.5, 0.75, 1.0]}
            acc = {g: {"bm": [], "w2": [], "near": []} for g in guides}
            rng = np.random.default_rng(20261224 + 100 * k + int(sig * 1000))
            for _ in range(NB):
                for g, ts in guides.items():
                    if len(ts) == 1:
                        c = guide_centers(k, ts[0])
                        x = sample_guide(rng, c, sig, BS)
                        lq = log_q(x, c, sig)
                    else:
                        cs = np.array([guide_centers(k, t) for t in ts])
                        tchoice = rng.integers(0, len(ts), size=BS)
                        x = np.empty((BS, N))
                        for i in range(len(ts)):
                            sel = tchoice == i
                            if sel.any():
                                x[sel] = sample_guide(rng, cs[i], sig, int(sel.sum()))
                        lqs = np.array([log_q(x, cs[i], sig) for i in range(len(ts))])
                        mx = lqs.max(axis=0)
                        lq = mx + np.log(np.exp(lqs - mx).mean(axis=0))
                    sA, lA = A.logpsi(x)
                    sB, lB = B.logpsi(x)
                    w = sA * sB * np.exp(lA + lB - lq)
                    acc[g]["bm"].append(w.mean())
                    acc[g]["w2"].append((w * w).mean())
                    acc[g]["near"].append(np.mean(np.abs(lB - lA) < math.log(10)))
            for g in guides:
                est, se = batch_stats(acc[g]["bm"])
                ess = est * est / float(np.mean(acc[g]["w2"])) if est != 0 else 0.0
                rows.append(dict(sigma=sig, k=k, guide=g, exact=Oex, est=est, se=se,
                                 rel_se=se / abs(Oex) if Oex else None,
                                 z_vs_exact=(est - Oex) / se if se > 0 else None,
                                 ess=ess, near_frac=float(np.mean(acc[g]["near"])),
                                 n=NB * BS))
                print(f"sig={sig} k={k} {g:9s} exact={Oex:.3e} est={est:.3e} +- {se:.1e} "
                      f"relSE={se/abs(Oex):.3g} ESS={ess:.2e} near={np.mean(acc[g]['near']):.3f}")
    return rows


def potential(x):
    v = -0.5 * np.sum(np.cos(2 * math.pi * x), axis=1)
    for i in range(N):
        for j in range(i + 1, N):
            d = mic(x[:, i] - x[:, j])
            v = v + 0.3 / np.sqrt(d * d + 0.25)
    return v


def local_energy(state, x):
    """Analytic: (laplacian det)/det = sum_ij (M^-1)_{j,i} M''_{i,j} per block,
    M_ij = exp(-(x_j-c_i)^2/(4 sig^2)). Checked against finite differences."""
    sig = state.sig
    lap_ratio = np.zeros(len(x))
    for coords, c in [(x[:, :M], state.up_c), (x[:, M:], state.dn_c)]:
        d = mic(coords[:, None, :] - c[None, :, None])
        mat = np.exp(-d * d / (4 * sig * sig))
        minv = np.linalg.inv(mat)
        mpp = (d * d / (4 * sig ** 4) - 1.0 / (2 * sig * sig)) * mat
        lap_ratio += np.einsum("nji,nij->n", minv, mpp)
    return -0.5 * lap_ratio + potential(x)


def coupling_part(sig=0.18):
    rows = []
    for k in (1, 2, 3, 5):
        upA, dnA, upB, dnB = centers(k)
        A, B = State(upA, dnA, sig), State(upB, dnB, sig)
        Oex = exact_O(k, sig)
        cmid = guide_centers(k, 0.5)
        cA, cB = guide_centers(k, 0.0), guide_centers(k, 1.0)
        bm = {key: [] for key in ("K_B", "K_A", "Ea", "Eb", "O")}
        rng = np.random.default_rng(777000 + k)
        for _ in range(NB):
            x = sample_guide(rng, cmid, sig, BS2)
            lq = log_q(x, cmid, sig)
            sA, lA = A.logpsi(x); sB, lB = B.logpsi(x)
            w = sA * sB * np.exp(lA + lB - lq)
            bm["O"].append(w.mean())
            bm["K_B"].append((w * local_energy(B, x)).mean())
            bm["K_A"].append((w * local_energy(A, x)).mean())
            for key, st, c in (("Ea", A, cA), ("Eb", B, cB)):
                xd = sample_guide(rng, c, sig, BS2)
                sd, ld = st.logpsi(xd)
                wd = np.exp(2 * ld - log_q(xd, c, sig))
                bm[key].append((wd * local_energy(st, xd)).mean())
        stats = {key: batch_stats(v) for key, v in bm.items()}
        K = 0.5 * (stats["K_A"][0] + stats["K_B"][0])
        seK = 0.5 * math.hypot(stats["K_A"][1], stats["K_B"][1])
        E0 = 0.5 * (stats["Ea"][0] + stats["Eb"][0])
        J = (K - Oex * E0) / (1 - Oex * Oex)
        seE0 = 0.5 * math.hypot(stats["Ea"][1], stats["Eb"][1])
        seJ = math.hypot(seK, Oex * seE0) / (1 - Oex * Oex)
        herm_z = (stats["K_A"][0] - stats["K_B"][0]) / math.hypot(stats["K_A"][1], stats["K_B"][1])
        tag = "unresolved (Muse)" if abs(J) < 2 * seJ else "resolved (Muse)"
        rows.append(dict(sigma=sig, k=k, exact_O=Oex, O_est=stats["O"][0], O_se=stats["O"][1],
                         Ea=stats["Ea"], Eb=stats["Eb"], K=K, seK=seK, herm_z=herm_z,
                         J=J, seJ=seJ, tag=tag, n=NB * BS2))
        print(f"k={k} Oex={Oex:.3e} Ea={stats['Ea'][0]:.5f}+-{stats['Ea'][1]:.1e} "
              f"Eb={stats['Eb'][0]:.5f}+-{stats['Eb'][1]:.1e} K={K:.3e}+-{seK:.1e} "
              f"herm_z={herm_z:.2f} J={J:.3e}+-{seJ:.1e} {tag}")
    return rows


if __name__ == "__main__":
    out = {"agent": "Muse", "model": "Muse Spark", "item": "O-37",
           "overlap": overlap_part(), "coupling": coupling_part()}
    with open("results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote results.json")
