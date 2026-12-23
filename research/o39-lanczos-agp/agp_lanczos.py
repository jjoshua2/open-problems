"""O-39: AGP/Slater-Jastrow host + Lanczos steps, exact small Hubbard clusters.
Own implementation. Basis = product of up-combinations x down-combinations.
Spin-orbital order: up orbitals 0..N-1, down N..2N-1; canonical state
c^dag_{p_k}...c^dag_{p_1}|0>, p_1<...<p_k. Hop sign within a spin sector:
(-1)^{#occupied strictly between i and j in that sector} (the other sector
contributes a constant that cancels). AGP amplitude det F[U,D] is checked
against explicit pair-creator action on a tiny system in sign_test().
"""
import itertools, json, time
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy.optimize import minimize

def combos(N, m):
    cs = list(itertools.combinations(range(N), m))
    masks = np.array([sum(1 << i for i in c) for c in cs], dtype=np.int64)
    pos = {int(mk): i for i, mk in enumerate(masks)}
    return cs, masks, pos

def bonds(Lx, Ly):
    bs = []
    for x in range(Lx):
        for y in range(Ly):
            i = x * Ly + y
            bs.append((i, ((x + 1) % Lx) * Ly + y))
            bs.append((i, x * Ly + (y + 1) % Ly))
    return bs

def hop_matrix(N, m, bs):
    """Single-spin kinetic matrix K (without -t): K[dest,src]=sign."""
    cs, masks, pos = combos(N, m)
    rows, cols, vals = [], [], []
    for ci, c in enumerate(cs):
        occ = set(c)
        for i, j in bs:
            for a, b in ((i, j), (j, i)):  # hop b -> a
                if b in occ and a not in occ:
                    between = sum(1 for q in occ if min(a, b) < q < max(a, b))
                    new = tuple(sorted((occ - {b}) | {a}))
                    rows.append(pos[sum(1 << q for q in new)])
                    cols.append(ci); vals.append((-1.0) ** between)
    return sparse.csr_matrix((vals, (rows, cols)), shape=(len(cs), len(cs)))

class Cluster:
    def __init__(self, Lx, Ly, m, U=8.0):
        self.Lx, self.Ly, self.N, self.m, self.U = Lx, Ly, Lx * Ly, m, U
        self.bs = bonds(Lx, Ly)
        self.cs, self.masks, self.pos = combos(self.N, m)
        self.nc = len(self.cs)
        self.K = hop_matrix(self.N, m, self.bs)  # same for up/down
        occ = np.zeros((self.nc, self.N))
        for ci, c in enumerate(self.cs):
            occ[ci, list(c)] = 1.0
        self.occ = occ
        self.docc = occ @ occ.T  # [up,down] double occupancy count
        # displacement classes for Jastrow: v by (|dx|_min, |dy|_min)
        self.coords = np.array([(x, y) for x in range(Lx) for y in range(Ly)], float)
    def Hpsi(self, psi):
        # psi[up,down]; H = -t(K_up psi + psi K_down^T) + U*docc*psi, t=1
        return -(self.K @ psi + psi @ self.K.T) + self.U * self.docc * psi
    def Tpsi(self, psi):
        return -(self.K @ psi + psi @ self.K.T)
    def Vpsi(self, psi):
        return self.U * self.docc * psi
    def energy(self, psi):
        p = psi.ravel(); Hp = self.Hpsi(psi).ravel()
        return float(p @ Hp / (p @ p))
    def exact_ground(self):
        nc = self.nc
        def mv(v):
            return self.Hpsi(v.reshape(nc, nc)).ravel()
        op = LinearOperator((nc * nc, nc * nc), matvec=mv, dtype=float)
        val, vec = eigsh(op, k=1, which='SA', tol=1e-12)
        return float(val[0]), vec[:, 0].reshape(nc, nc)

def sign_test():
    """Compare det F[U,D] with explicit (P^dag)^m/m! |0>, P^dag=sum F_ij a_i^dag b_j^dag,
    in full spin-orbital Fock space, N=4 sites, m=2."""
    N, m = 4, 2
    rng = np.random.default_rng(3)
    F = rng.normal(size=(N, N)); F = F + F.T
    # full basis masks over 2N orbitals with m up (bits 0..N-1) and m down (N..2N-1)
    states = []
    for U in itertools.combinations(range(N), m):
        for D in itertools.combinations(range(N), m):
            mask = sum(1 << i for i in U) | sum(1 << (N + j) for j in D)
            states.append((U, D, mask))
    def apply_create(mask, p):
        if mask >> p & 1: return None, 0
        sign = (-1) ** bin(mask & ((1 << p) - 1)).count('1')
        return mask | (1 << p), sign
    # build P^dag action from vacuum through m applications
    vec = {0: 1.0}
    for _ in range(m):
        new = {}
        for mask, amp in vec.items():
            for i in range(N):
                for j in range(N):
                    m1, s1 = apply_create(mask, N + j)   # b_j^dag first (rightmost)
                    if m1 is None: continue
                    m2, s2 = apply_create(m1, i)          # then a_i^dag
                    if m2 is None: continue
                    new[m2] = new.get(m2, 0.0) + amp * F[i, j] * s1 * s2
        vec = new
    import math
    ratios = []
    for U, D, mask in states:
        det = np.linalg.det(F[np.ix_(U, D)])
        if abs(det) > 1e-9:
            ratios.append(vec.get(mask, 0.0) / math.factorial(m) / det)
    ratios = np.array(ratios)
    return float(ratios.mean()), float(ratios.std())

def bcs_F(cl, mu, ds, dd, tp=0.0, stripe=0.0):
    """Translation-invariant pairing matrix from BCS form factor f_k."""
    Lx, Ly, N = cl.Lx, cl.Ly, cl.N
    F = np.zeros((N, N))
    for nx in range(Lx):
        for ny in range(Ly):
            kx, ky = 2 * np.pi * nx / Lx, 2 * np.pi * ny / Ly
            xi = -2 * (np.cos(kx) + np.cos(ky)) - 4 * tp * np.cos(kx) * np.cos(ky) - mu
            gap = ds + dd * (np.cos(kx) - np.cos(ky))
            fk = gap / (xi + np.sqrt(xi * xi + gap * gap)) if abs(gap) > 1e-14 else (0.0 if xi > 0 else 1e6)
            for i in range(N):
                for j in range(N):
                    d = cl.coords[i] - cl.coords[j]
                    F[i, j] += fk * np.cos(kx * d[0] + ky * d[1]) / N
    if stripe != 0.0:
        # modulate by cos(pi * x_mid): stripe pair-density wave component
        xm = 0.5 * (cl.coords[:, 0][:, None] + cl.coords[:, 0][None, :])
        F = F * (1.0 + stripe * np.cos(np.pi * xm))
    return F

def jastrow_factor(cl, v1, v2, gamma):
    """exp(-0.5 sum_ij v_ij n_i n_j - gamma * doublons), v by displacement class."""
    N = cl.N
    V = np.zeros((N, N))
    for i in range(N):
        for j in range(N):
            if i == j: continue
            d = np.abs(cl.coords[i] - cl.coords[j])
            d = np.minimum(d, [cl.Lx, cl.Ly] - d)
            r2 = d[0] ** 2 + d[1] ** 2
            V[i, j] = v1 if r2 == 1 else (v2 if r2 == 2 else 0.0)
    occ = cl.occ
    quad = (np.einsum('ci,ij,cj->c', occ, V, occ)[:, None]
            + np.einsum('ci,ij,cj->c', occ, V, occ)[None, :]
            + 2.0 * occ @ V @ occ.T)
    return np.exp(-0.5 * quad - gamma * cl.docc)

def agp_psi(cl, F):
    cs = cl.cs
    A = F[np.ix_(np.arange(cl.N), np.arange(cl.N))]
    # tensor[ui,di,a,b] = F[U[ui,a], D[di,b]]
    Uidx = np.array(cs)  # nc x m
    T = F[Uidx[:, None, :, None], Uidx[None, :, None, :]]
    return np.linalg.det(T.reshape(cl.nc * cl.nc, cl.m, cl.m)).reshape(cl.nc, cl.nc)

def host_psi(cl, params, kind='agp'):
    mu, ds, dd, tp, stripe, v1, v2, gamma = params
    if kind == 'agp':
        psi = agp_psi(cl, bcs_F(cl, mu, ds, dd, tp, stripe))
    else:
        raise ValueError(kind)
    return psi * jastrow_factor(cl, v1, v2, gamma)

def krylov_ritz(cl, psi, basis_vecs):
    """Ritz energies in span of basis_vecs (list of matrices)."""
    B = [b.ravel() for b in basis_vecs]
    S = np.array([[a @ b for b in B] for a in B])
    Hm = np.array([[a @ cl.Hpsi(b.reshape(psi.shape)).ravel() for b in B] for a in B])
    # symmetric generalized eig, truncating (near-)dependent directions
    w, Q = np.linalg.eigh(0.5 * (S + S.T))
    keep = w > 1e-10 * w.max()
    X = Q[:, keep] / np.sqrt(w[keep])
    A = X.T @ Hm @ X
    A = 0.5 * (A + A.T)
    return sorted(np.linalg.eigvalsh(A).tolist())

def run_cluster(Lx, Ly, m, U=8.0, maxiter=400):
    cl = Cluster(Lx, Ly, m, U)
    t0 = time.time()
    E_exact, gs = cl.exact_ground()
    print(f"{Lx}x{Ly} m={m} U={U} nc={cl.nc} dim={cl.nc**2} E_exact/site={E_exact/cl.N:.8f} ({time.time()-t0:.1f}s)", flush=True)
    x0 = np.array([-0.78, 0.0, 1.45, -0.39, 0.0, -0.06, -0.19, 1.05])
    cnt = [0]
    def obj(p):
        cnt[0] += 1
        psi = host_psi(cl, p)
        n = np.linalg.norm(psi)
        if not np.isfinite(n) or n == 0: return 1e6
        e = cl.energy(psi / n)
        if cnt[0] % 50 == 0:
            print(f"    eval {cnt[0]} E/site {e/cl.N:.6f}", flush=True)
        return e
    print("  start E/site", obj(x0) / cl.N, flush=True)
    res = minimize(obj, x0, method='Nelder-Mead',
                   options=dict(maxfev=maxiter, xatol=1e-3, fatol=1e-6, adaptive=True))
    p = res.x
    psi = host_psi(cl, p); psi = psi / np.linalg.norm(psi)
    E0 = cl.energy(psi)
    Hp = cl.Hpsi(psi)
    var = float(np.sum(Hp ** 2) - E0 ** 2)
    overlap = abs(float(np.sum(psi * gs)))
    out = dict(Lx=Lx, Ly=Ly, m=m, U=U, E_exact=E_exact, E_host=E0,
               params=p.tolist(), var_host=var, overlap_host=overlap,
               opt_evals=int(res.nfev), opt_time=time.time() - t0)
    # Lanczos / Krylov steps
    H2p = cl.Hpsi(Hp)
    out['E_lanczos1'] = krylov_ritz(cl, psi, [psi, Hp])[0]
    out['E_lanczos2'] = krylov_ritz(cl, psi, [psi, Hp, H2p])[0]
    out['E_split_TV'] = krylov_ritz(cl, psi, [psi, cl.Tpsi(psi), cl.Vpsi(psi)])[0]
    out['E_split_TV_H'] = krylov_ritz(cl, psi, [psi, cl.Tpsi(psi), cl.Vpsi(psi), Hp])[0]
    for k in ['E_host', 'E_lanczos1', 'E_lanczos2', 'E_split_TV']:
        gap = out[k] - E_exact
        print(f"  {k}: E/site={out[k]/cl.N:.8f} gap/site={gap/cl.N:.6f} "
              f"closure={1-gap/(E0-E_exact):.3f}", flush=True)
    print("  params", np.round(p, 4), "var/site^2", var / cl.N ** 2, "overlap", overlap, flush=True)
    return out


def disp_classes(cl):
    classes = {}
    for i in range(cl.N):
        for j in range(cl.N):
            d = np.abs(cl.coords[i] - cl.coords[j])
            d = np.minimum(d, [cl.Lx, cl.Ly] - d)
            classes.setdefault((int(d[0]), int(d[1])), []).append((i, j))
    return sorted(classes.items())

def free_F(cl, fvals, classes):
    F = np.zeros((cl.N, cl.N))
    for v, (_, pairs) in zip(fvals, classes):
        for i, j in pairs:
            F[i, j] = v
    return F

def run_free(Lx, Ly, m, U=8.0, maxfev=350):
    cl = Cluster(Lx, Ly, m, U)
    classes = disp_classes(cl)
    print(f"free-F {Lx}x{Ly} m={m} classes={[c for c,_ in classes]}", flush=True)
    E_exact, gs = cl.exact_ground()
    print(f"  E_exact/site={E_exact/cl.N:.8f}", flush=True)
    # init F from BCS params that were good on 3x3, averaged per class
    F0 = bcs_F(cl, -0.8, 0.0, 1.48, -0.4, 0.0)
    f0 = np.array([np.mean([F0[i, j] for i, j in pairs]) for _, pairs in classes])
    x0 = np.concatenate([f0, [-0.06, -0.19, 1.05]])
    cnt = [0]; best = [1e9, None]
    def obj(p):
        cnt[0] += 1
        psi = agp_psi(cl, free_F(cl, p[:-3], classes)) * jastrow_factor(cl, *p[-3:])
        n = np.linalg.norm(psi)
        if not np.isfinite(n) or n == 0: return 1e6
        e = cl.energy(psi / n)
        if e < best[0]: best[0] = e; best[1] = p.copy()
        if cnt[0] % 50 == 0:
            print(f"    eval {cnt[0]} E/site {e/cl.N:.6f} best {best[0]/cl.N:.6f}", flush=True)
        return e
    print("  start E/site", obj(x0) / cl.N, flush=True)
    res = minimize(obj, x0, method='Nelder-Mead',
                   options=dict(maxfev=maxfev, xatol=1e-3, fatol=1e-7, adaptive=True))
    p = best[1]
    psi = agp_psi(cl, free_F(cl, p[:-3], classes)) * jastrow_factor(cl, *p[-3:])
    psi = psi / np.linalg.norm(psi)
    E0 = cl.energy(psi); Hp = cl.Hpsi(psi); H2p = cl.Hpsi(Hp)
    out = dict(kind='freeF', Lx=Lx, Ly=Ly, m=m, U=U, E_exact=E_exact, E_host=E0,
               params=p.tolist(), classes=[list(c) for c, _ in classes],
               var_host=float(np.sum(Hp**2) - E0**2),
               overlap_host=abs(float(np.sum(psi * gs))), opt_evals=cnt[0])
    out['E_lanczos1'] = krylov_ritz(cl, psi, [psi, Hp])[0]
    out['E_lanczos2'] = krylov_ritz(cl, psi, [psi, Hp, H2p])[0]
    out['E_split_TV'] = krylov_ritz(cl, psi, [psi, cl.Tpsi(psi), cl.Vpsi(psi)])[0]
    for k in ['E_host', 'E_lanczos1', 'E_lanczos2', 'E_split_TV']:
        gap = out[k] - E_exact
        print(f"  {k}: E/site={out[k]/cl.N:.8f} gap/site={gap/cl.N:.6f} closure={1-gap/(E0-E_exact):.3f}", flush=True)
    print("  params", np.round(p, 4), "overlap", out['overlap_host'], flush=True)
    return out

def mf_orbitals(cl, h, stripe_q=None):
    """AF (or stripe) mean-field occupied orbitals for up/down."""
    N = cl.N
    T = np.zeros((N, N))
    for i, j in cl.bs:
        T[i, j] -= 1.0; T[j, i] -= 1.0
    stag = np.array([(-1.0) ** (int(x) + int(y)) for x, y in cl.coords])
    if stripe_q is not None:
        stag = np.cos(stripe_q * cl.coords[:, 0])
    outs = []
    for s in (+1, -1):
        w, V = np.linalg.eigh(T + s * h * np.diag(stag))
        outs.append(V[:, :cl.m])
    return outs  # Phi_up, Phi_down

def sj_psi(cl, h, v1, v2, gamma, stripe_q=None):
    Pu, Pd = mf_orbitals(cl, h, stripe_q)
    Uidx = np.array(cl.cs)
    du = np.linalg.det(Pu[Uidx])          # det over occupied rows, all up configs
    dd = np.linalg.det(Pd[Uidx])
    return np.outer(du, dd) * jastrow_factor(cl, v1, v2, gamma)

def analyze(cl, psi, E_exact, gs, label):
    psi = psi / np.linalg.norm(psi)
    E0 = cl.energy(psi); Hp = cl.Hpsi(psi); H2p = cl.Hpsi(Hp)
    out = dict(label=label, E_exact=E_exact, E_host=E0,
               var_host=float(np.sum(Hp**2) - E0**2),
               overlap_host=abs(float(np.sum(psi * gs))))
    out['E_lanczos1'] = krylov_ritz(cl, psi, [psi, Hp])[0]
    out['E_lanczos2'] = krylov_ritz(cl, psi, [psi, Hp, H2p])[0]
    out['E_split_TV'] = krylov_ritz(cl, psi, [psi, cl.Tpsi(psi), cl.Vpsi(psi)])[0]
    for k in ['E_host', 'E_lanczos1', 'E_lanczos2', 'E_split_TV']:
        gap = out[k] - E_exact
        print(f"  [{label}] {k}: E/site={out[k]/cl.N:.8f} gap/site={gap/cl.N:.6f} "
              f"closure={1-gap/(E0-E_exact):.3f}", flush=True)
    print(f"  [{label}] overlap={out['overlap_host']:.4f} var/site^2={out['var_host']/cl.N**2:.5f}", flush=True)
    return out

def run_sj_and_agp(Lx, Ly, m, U=8.0, maxfev_sj=200, maxfev_agp=400):
    cl = Cluster(Lx, Ly, m, U)
    E_exact, gs = cl.exact_ground()
    print(f"{Lx}x{Ly} m={m} U={U} E_exact/site={E_exact/cl.N:.8f}", flush=True)
    results = []
    # --- Slater-Jastrow host, AF and stripe variants
    for label, q in [('SJ-AF', None), ('SJ-stripe', np.pi / 2)]:
        cnt = [0]; best = [1e9, None]
        def obj(p, q=q):
            cnt[0] += 1
            psi = sj_psi(cl, p[0], p[1], p[2], p[3], stripe_q=q)
            n = np.linalg.norm(psi)
            if not np.isfinite(n) or n == 0: return 1e6
            e = cl.energy(psi / n)
            if e < best[0]: best[0] = e; best[1] = p.copy()
            return e
        x0 = np.array([0.5, 0.05, 0.0, 0.8])
        simplex = x0 + np.diag([0.3, 0.1, 0.1, 0.4])
        minimize(obj, x0, method='Nelder-Mead',
                 options=dict(maxfev=maxfev_sj, xatol=1e-3, fatol=1e-7,
                              initial_simplex=np.vstack([x0, simplex])))
        p = best[1]
        print(f"  {label} params h,v1,v2,gamma={np.round(p,4)} evals={cnt[0]}", flush=True)
        out = analyze(cl, sj_psi(cl, *p, stripe_q=q), E_exact, gs, label)
        out.update(kind=label, Lx=Lx, Ly=Ly, m=m, U=U, params=p.tolist())
        results.append(out)
    # --- free-F AGP initialized from best SJ (F = Phi_up Phi_down^T gives SJ dets)
    classes = disp_classes(cl)
    Pu, Pd = mf_orbitals(cl, results[0]['params'][0])
    F0 = Pu @ Pd.T
    f0 = np.array([np.mean([F0[i, j] for i, j in pairs]) for _, pairs in classes])
    f0 = f0 / np.max(np.abs(f0))
    x0 = np.concatenate([f0, results[0]['params'][1:]])
    cnt = [0]; best = [1e9, None]
    def obj2(p):
        cnt[0] += 1
        psi = agp_psi(cl, free_F(cl, p[:-3], classes)) * jastrow_factor(cl, *p[-3:])
        n = np.linalg.norm(psi)
        if not np.isfinite(n) or n == 0: return 1e6
        e = cl.energy(psi / n)
        if e < best[0]: best[0] = e; best[1] = p.copy()
        if cnt[0] % 50 == 0:
            print(f"    AGP eval {cnt[0]} best E/site {best[0]/cl.N:.6f}", flush=True)
        return e
    print("  AGP start E/site", obj2(x0) / cl.N, flush=True)
    steps = np.concatenate([0.15 * np.ones(len(f0)), [0.1, 0.1, 0.3]])
    minimize(obj2, x0, method='Nelder-Mead',
             options=dict(maxfev=maxfev_agp, xatol=1e-3, fatol=1e-7,
                          initial_simplex=np.vstack([x0, x0 + np.diag(steps)])))
    p = best[1]
    psi = agp_psi(cl, free_F(cl, p[:-3], classes)) * jastrow_factor(cl, *p[-3:])
    out = analyze(cl, psi, E_exact, gs, 'AGP-freeF')
    out.update(kind='AGP-freeF', Lx=Lx, Ly=Ly, m=m, U=U, params=p.tolist(),
               classes=[list(c) for c, _ in classes], opt_evals=cnt[0])
    results.append(out)
    return results


if __name__ == '__main__':
    print("sign test ratio mean/std:", sign_test())
    results = []
    results += run_sj_and_agp(3, 3, 4, maxfev_sj=150, maxfev_agp=250)
    results += run_sj_and_agp(4, 3, 5, maxfev_sj=200, maxfev_agp=400)
    json.dump(results, open('results_exact.json', 'w'), indent=1)
