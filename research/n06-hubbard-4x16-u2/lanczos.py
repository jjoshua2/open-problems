"""Evaluate Krylov moments of the host on samples from |psi0|^2 and solve the Lanczos Ritz problems.
Checkpoint: per-sample moment rows are appended to an .npy-backed file after every sample."""
import numpy as np, sys, os, time, argparse, json
import host, sampler as S, jastrow as J, engine as E
from hub import bonds, adjacency

def ritz(m, p, split=False):
    """m: moments mu_0..mu_5. p = number of Lanczos steps (basis psi, H psi, ..., H^p psi)."""
    S = np.array([[m[a + b] for b in range(p + 1)] for a in range(p + 1)])
    Hm = np.array([[m[a + b + 1] for b in range(p + 1)] for a in range(p + 1)])
    # symmetric orthogonalization with cutoff
    w, V = np.linalg.eigh(S)
    keep = w > 1e-12 * w.max()
    V = V[:, keep] / np.sqrt(w[keep])
    ev, vec = np.linalg.eigh(V.T @ Hm @ V)
    c = V @ vec[:, 0]
    return ev[0], c

def split_ritz(m, cov):
    """span{psi, T psi, V psi}: needs extra moments. Not used here."""
    raise NotImplementedError

def moments_from_rows(R):
    # R columns: b1, b2, b3, b2^2, b2*b3  (stored)
    m = np.zeros(6); m[0] = 1
    m[1] = R[:, 0].mean(); m[2] = R[:, 1].mean(); m[3] = R[:, 2].mean(); m[4] = R[:, 3].mean(); m[5] = R[:, 4].mean()
    return m

def jackknife(R, nb=50):
    ns = len(R); blocks = np.array_split(np.arange(ns), nb)
    res = {0: [], 1: [], 2: []}
    coefs = {1: [], 2: []}
    for b in blocks:
        mask = np.ones(ns, bool); mask[b] = False
        m = moments_from_rows(R[mask])
        res[0].append(m[1])
        for p in (1, 2):
            e, c = ritz(m, p); res[p].append(e); coefs[p].append(c)
    out = {}
    m = moments_from_rows(R)
    out[0] = (m[1], np.sqrt((nb - 1) / nb * np.sum((np.array(res[0]) - np.mean(res[0])) ** 2)))
    for p in (1, 2):
        e, c = ritz(m, p); arr = np.array(res[p])
        out[p] = (e, np.sqrt((nb - 1) / nb * np.sum((arr - arr.mean()) ** 2)), c)
    return out, m

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nf", type=int); ap.add_argument("--tag", default="uhf"); ap.add_argument("--ns", type=int, default=400)
    ap.add_argument("--seed", type=int, default=11); ap.add_argument("--nojastrow", action="store_true")
    a = ap.parse_args()
    n = 64; nf = a.nf; U = 2.0
    A, N = host.pad_adj(adjacency(n, bonds(4, 16)))
    d = np.load(f"orb_{a.tag}_{nf}.npz"); Mu, Md = d["Mu"], d["Md"]
    C, nc = J.classes()
    if a.nojastrow:
        theta = np.zeros(1 + 2 * nc)
    else:
        theta = np.load(f"jastrow_{a.tag}_{nf}.npz")["theta"]
    g, Vc, Vs = J.mats(theta, C, nc)
    lab = f"{a.tag}_{nf}" + ("_noj" if a.nojastrow else "")
    fn = f"krylov_{lab}_seed{a.seed}.npy"
    rows = list(np.load(fn)) if os.path.exists(fn) else []
    stf = f"state_{lab}_seed{a.seed}.npz"
    if os.path.exists(stf):
        st = np.load(stf); up = np.uint64(int(st["up"]) % (1 << 64)); dn = np.uint64(int(st["dn"]) % (1 << 64)); done_burn = True
    else:
        rng = np.random.default_rng(a.seed)
        up = np.uint64(sum(1 << int(s) for s in rng.permutation(n)[:nf])); dn = np.uint64(sum(1 << int(s) for s in rng.permutation(n)[:nf]))
        done_burn = False
    t0 = time.time()
    k0 = len(rows)
    for k in range(k0, a.ns):
        ou, od, oe, acc, up, dn = S.mc(np.uint64(up), np.uint64(dn), Mu, Md, A, N, U, g, Vc, Vs, 200 if not done_burn else 0, 1, 4, a.seed * 100003 + k, 0.2)
        up = np.uint64(up); dn = np.uint64(dn)
        done_burn = True
        r, ncf, err = E.krylov(ou[0], od[0], A, N, Mu, Md, Vc, Vs, g, U, 1500000)
        assert err == 0
        rows.append([r[1], r[2], r[3], r[4], r[5], oe[0]])
        np.save(fn, np.array(rows)); np.savez(stf, up=up, dn=dn)
        R = np.array(rows)
        if (k % 10 == 0 and len(R) >= 20) or k == a.ns - 1:
            try:
                o, m = jackknife(R[:, :5], nb=min(20, len(R)))
                print(f"{lab} k {k+1} host {o[0][0]:.5f}+-{o[0][1]:.5f} L1 {o[1][0]:.5f}+-{o[1][1]:.5f} L2 {o[2][0]:.5f}+-{o[2][1]:.5f} t {time.time()-t0:.0f}s", flush=True)
            except Exception as ex:
                print("k", k, "err", ex, flush=True)
