"""O-02: spin-rotation-invariant pair operator exp(a(r)+b(r) S_i.S_j).

Exact spin-space VMC test: N=6, 2D harmonic trap (omega=1) + Coulomb,
singlet AGP base (exact S=0), pair operator product over all pairs applied
in the Sz=0 sector (dim 20). Channel Jastrows u_s, u_t with exact cusp
slopes 1 (singlet, d=2) and 1/3 (triplet); a=(u_s+3u_t)/4, b=u_t-u_s.
"""
import itertools, json, sys
import numpy as np

N, M = 6, 3
CONFIGS = list(itertools.combinations(range(N), M))  # up sets
CIDX = {c: i for i, c in enumerate(CONFIGS)}
DIM = len(CONFIGS)
# fermionic sign of permutation (ups ascending, downs ascending)
SIGNS = np.ones(DIM)
for ci, up in enumerate(CONFIGS):
    perm = list(up) + [i for i in range(N) if i not in up]
    inv = sum(1 for a in range(N) for b in range(a+1, N) if perm[a] > perm[b])
    SIGNS[ci] = -1.0 if inv % 2 else 1.0
PAIRS = list(itertools.combinations(range(N), 2))
# pair action index tables: for pair (i,j), partner config index or -1 if parallel
PARTNER = {}
for (i, j) in PAIRS:
    p = np.full(DIM, -1, dtype=int)
    for ci, up in enumerate(CONFIGS):
        s = set(up)
        if (i in s) != (j in s):
            s2 = set(s); s2 ^= {i, j}
            p[ci] = CIDX[tuple(sorted(s2))]
    PARTNER[(i, j)] = p

def orbitals(X):
    # X (...,N,2); HO orbitals phi0, phix, phiy (omega=1), unnormalized ok
    r2 = (X**2).sum(-1)
    g = np.exp(-0.5 * r2)
    return np.stack([g, X[..., 0]*g, X[..., 1]*g], axis=-1)  # (...,N,3)

def base_vector(X):
    """Singlet AGP components Psi_U(X), X (C,N,2) -> (C,DIM)."""
    Phi = orbitals(X)                       # C,N,3
    G = Phi @ np.swapaxes(Phi, -1, -2)      # C,N,N pair kernel
    C = X.shape[0]
    out = np.empty((C, DIM))
    for ci, up in enumerate(CONFIGS):
        dn = [i for i in range(N) if i not in up]
        sub = G[:, list(up), :][:, :, dn]   # C,3,3
        out[:, ci] = SIGNS[ci] * np.linalg.det(sub)
    return out

def pair_distances(X):
    d = X[:, :, None, :] - X[:, None, :, :]
    r = np.sqrt((d**2).sum(-1) + 1e-300)
    return np.stack([r[:, i, j] for (i, j) in PAIRS], axis=1)  # C,15

def channel_u(r, kind, p):
    """Return u_s, u_t arrays shaped like r. p dict of params."""
    rho = p['rho']; w = p['w']
    cusp_s = rho * 1.0 * (1 - np.exp(-r/rho))          # slope 1 at 0
    cusp_t = rho * (1/3) * (1 - np.exp(-r/rho))        # slope 1/3 at 0
    bulk = np.exp(-(r/w)**2)
    if kind == 'none':
        return np.zeros_like(r), np.zeros_like(r)
    if kind == 'common':   # u_s = u_t: b=0, slope free
        u = p['slope']*rho*(1-np.exp(-r/rho)) + p['beta']*bulk
        return u, u.copy()
    if kind == 'cusp_only':  # exact channel cusps, common bulk
        return cusp_s + p['beta']*bulk, cusp_t + p['beta']*bulk
    if kind == 'full':
        return cusp_s + p['beta_s']*bulk, cusp_t + p['beta_t']*bulk
    if kind == 'sz':  # handled separately (diagonal in Sz basis)
        raise ValueError
    raise ValueError(kind)

def apply_operator(vec, X, kind, p):
    """vec (C,DIM) base components -> O vec, product over pairs in PAIRS order."""
    if kind == 'none':
        return vec.copy()
    r = pair_distances(X)                    # C,15
    us, ut = channel_u(r, kind, p)
    a = 0.25*(us + 3*ut); b = ut - us        # C,15
    v = vec.copy()
    for k, (i, j) in enumerate(PAIRS):
        ak, bk = a[:, k], b[:, k]
        par = PARTNER[(i, j)]
        parallel = par < 0
        # parallel: eigenvalue exp(a + b/4) = exp(u_t)
        v[:, parallel] *= np.exp(ak + 0.25*bk)[:, None]
        # antiparallel pairs: 2x2 mixing, apply once per unordered config pair
        idx = np.where(~parallel)[0]
        seen = idx[idx < par[idx]]
        partner = par[seen]
        e = np.exp(ak - 0.25*bk); ch = np.cosh(0.5*bk); sh = np.sinh(0.5*bk)
        v1 = v[:, seen].copy(); v2 = v[:, partner].copy()
        v[:, seen] = e[:, None]*(ch[:, None]*v1 + sh[:, None]*v2)
        v[:, partner] = e[:, None]*(sh[:, None]*v1 + ch[:, None]*v2)
    return v

def psi_vector(X, kind, p):
    return apply_operator(base_vector(X), X, kind, p)

def sz_jastrow_vector(X, p):
    """Diagonal Sz Jastrow: u_opp for antiparallel, u_par for parallel (contaminates)."""
    v = base_vector(X); r = pair_distances(X)
    rho, w = p['rho'], p['w']
    u_opp = rho*(1-np.exp(-r/rho)) + p['beta_s']*np.exp(-(r/w)**2)
    u_par = rho/3*(1-np.exp(-r/rho)) + p['beta_t']*np.exp(-(r/w)**2)
    logf = np.zeros((X.shape[0], DIM))
    for k, (i, j) in enumerate(PAIRS):
        par = PARTNER[(i, j)] < 0
        logf[:, par] += u_par[:, k][:, None]
        logf[:, ~par] += u_opp[:, k][:, None]
    return v * np.exp(logf)

def splus_residual(v):
    """||S+ v||^2/||v||^2 for v (DIM,) in Sz=0 sector = <S^2>."""
    # S+ maps Sz=0 configs to Sz=1 configs (m+1 ups)
    tgt = list(itertools.combinations(range(N), M+1))
    tidx = {c: i for i, c in enumerate(tgt)}
    w = np.zeros(len(tgt))
    for ci, up in enumerate(CONFIGS):
        for i in range(N):
            if i not in up:
                w[tidx[tuple(sorted(set(up) | {i}))]] += v[ci]
    return float(w @ w / (v @ v))

def local_energy(X, U, kind, p, h=2e-3):
    """X (C,N,2), U (C,) config index. FD kinetic, componentwise."""
    C = X.shape[0]
    psi0 = psi_vector(X, kind, p)[np.arange(C), U]
    lap = np.zeros(C)
    for i in range(N):
        for d in range(2):
            Xp = X.copy(); Xp[:, i, d] += h
            Xm = X.copy(); Xm[:, i, d] -= h
            lap += (psi_vector(Xp, kind, p)[np.arange(C), U]
                    + psi_vector(Xm, kind, p)[np.arange(C), U] - 2*psi0) / h**2
    r = pair_distances(X)
    V = 0.5*(X**2).sum(axis=(1, 2)) + (1.0/r).sum(axis=1)
    return -0.5*lap/psi0 + V

def sample(kind, p, nchains=128, burn=3000, steps=12000, thin=10, seed=1, step=0.55):
    rng = np.random.default_rng(seed)
    X = rng.normal(scale=1.0, size=(nchains, N, 2))
    U = rng.integers(0, DIM, size=nchains)
    vec = psi_vector(X, kind, p)
    cur = vec[np.arange(nchains), U]
    Xs, Us, chain = [], [], []
    acc = att = 0
    for s in range(burn + steps):
        if s % 5 == 4:
            # spin swap proposal: pick random antiparallel pair per chain via random config
            U2 = rng.integers(0, DIM, size=nchains)
            # symmetric proposal over configs: accept |psi_U2|^2/|psi_U|^2
            new = vec[np.arange(nchains), U2]
            ratio = (new/cur)**2
            ok = rng.random(nchains) < np.minimum(1, ratio)
            U = np.where(ok, U2, U); cur = np.where(ok, new, cur)
        else:
            i = rng.integers(0, N, size=nchains)
            X2 = X.copy()
            X2[np.arange(nchains), i] += rng.normal(scale=step, size=(nchains, 2))
            vec2 = psi_vector(X2, kind, p)
            new = vec2[np.arange(nchains), U]
            ratio = (new/cur)**2
            ok = rng.random(nchains) < np.minimum(1, ratio)
            att += nchains; acc += int(ok.sum())
            X = np.where(ok[:, None, None], X2, X)
            vec = np.where(ok[:, None], vec2, vec)
            cur = np.where(ok, new, cur)
        if s >= burn and (s - burn) % thin == 0:
            Xs.append(X.copy()); Us.append(U.copy())
            chain.append(np.arange(nchains))
    return (np.concatenate(Xs), np.concatenate(Us), np.concatenate(chain),
            acc/max(att, 1))

def energy_estimate(X, U, chain, kind, p):
    E = local_energy(X, U, kind, p)
    # chain jackknife / chain means
    chains = np.unique(chain)
    means = np.array([E[chain == c].mean() for c in chains])
    return float(E.mean()), float(means.std(ddof=1)/np.sqrt(len(chains))), float(E.std()), E

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    X = rng.normal(size=(4, N, 2))
    p = dict(rho=0.8, w=1.5, beta=0.0, beta_s=0.3, beta_t=-0.2, slope=0.5)
    for kind in ['none', 'common', 'cusp_only', 'full']:
        v = psi_vector(X, kind, p)
        print(kind, 'max <S^2> =', max(splus_residual(v[c]) for c in range(4)))
    v = sz_jastrow_vector(X, p)
    print('sz jastrow max <S^2> =', max(splus_residual(v[c]) for c in range(4)))
    # cusp slopes, N=2 reduction: channel factors exp(u_c(r)) slope at 0
    r = np.array([1e-6, 2e-6])
    us, ut = channel_u(r, 'full', p)
    print('u_s slope', (us[1]-us[0])/1e-6, 'u_t slope', (ut[1]-ut[0])/1e-6)
