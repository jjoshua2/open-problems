"""Cost of host amplitude, local energy, and one Lanczos step vs system size.
Synthetic AGP host: det F[U,D] x Jastrow, square LxL, m=round(0.4583 N)
(8x48 filling), random decaying F. Vectorized rank-1 hop ratios:
up hop b->a ratio = sum_c F[a,D_c] Minv[c,pos(b)], M=F[U,D].
Lanczos amplitude psi1(x)=psi(x)(1+alpha E_L(x)): a proposed MCMC move needs
E_L at the proposed config, i.e. all connected hop ratios there.
"""
import json, time
import numpy as np

def setup(L, seed=0):
    rng = np.random.default_rng(seed)
    N = L * L; m = int(round(0.458333 * N))
    coords = np.array([(x, y) for x in range(L) for y in range(L)], float)
    d = coords[:, None, :] - coords[None, :, :]
    d = np.minimum(np.abs(d), L - np.abs(d))
    r2 = (d ** 2).sum(-1)
    F = np.exp(-0.3 * r2) * (1 + 0.1 * rng.normal(size=(N, N)))
    F = 0.5 * (F + F.T)
    bonds = []
    for x in range(L):
        for y in range(L):
            i = x * L + y
            bonds.append((i, ((x + 1) % L) * L + y)); bonds.append((i, x * L + (y + 1) % L))
    U = np.sort(rng.choice(N, m, replace=False)); D = np.sort(rng.choice(N, m, replace=False))
    return N, m, F, bonds, U, D

def hop_list(bonds, occ_set):
    out = []
    for i, j in bonds:
        if i in occ_set and j not in occ_set: out.append((i, j))
        if j in occ_set and i not in occ_set: out.append((j, i))
    return out

def local_energy_ratios(F, bonds, U, D):
    """All connected hop amplitude ratios (AGP part) + count. Jastrow ratio is
    O(1) with cached fields and omitted; signs omitted (cost only)."""
    M = F[np.ix_(U, D)]; Minv = np.linalg.inv(M)
    posU = {s: k for k, s in enumerate(U)}; posD = {s: k for k, s in enumerate(D)}
    hu = hop_list(bonds, set(U.tolist())); hd = hop_list(bonds, set(D.tolist()))
    # up hops: rows F[a,D], columns Minv[:,pos(b)]
    a = np.array([x[1] for x in hu]); b = np.array([posU[x[0]] for x in hu])
    ru = np.einsum('kb,bk->k', F[np.ix_(a, D)], Minv[:, b])
    # down hops: ratio = sum_c Minv[pos(b),c] F[U_c,a]
    a2 = np.array([x[1] for x in hd]); b2 = np.array([posD[x[0]] for x in hd])
    rd = np.einsum('kc,ck->k', Minv[b2, :], F[np.ix_(U, a2)])
    return ru, rd

def bench(fn, reps):
    fn(); t = time.time()
    for _ in range(reps): fn()
    return (time.time() - t) / reps

if __name__ == '__main__':
    rows = []
    for L in [6, 8, 10, 12, 16, 20]:
        N, m, F, bonds, U, D = setup(L)
        reps = max(5, int(2e5 / N ** 2))
        t_det = bench(lambda: np.linalg.det(F[np.ix_(U, D)]), reps)
        t_el = bench(lambda: local_energy_ratios(F, bonds, U, D), reps)
        ru, rd = local_energy_ratios(F, bonds, U, D)
        nconn = len(ru) + len(rd)
        rows.append(dict(L=L, N=N, m=m, nconn=nconn, t_det=t_det, t_eloc=t_el))
        print(f"L={L} N={N} m={m} nconn={nconn} det={t_det*1e3:.3f}ms "
              f"E_L(all ratios+inv)={t_el*1e3:.3f}ms ratio={t_el/t_det:.2f}", flush=True)
    json.dump(rows, open('cost.json', 'w'), indent=1)
