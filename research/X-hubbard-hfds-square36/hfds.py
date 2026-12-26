"""Hidden Fermion Determinant State (Robledo Moreno et al., PNAS 2022) for the 2D Hubbard model, in JAX.

Configuration layout follows the verifier: x[..., :n] = down occupations, x[..., n:] = up occupations.
Per spin sigma the amplitude is det M_sigma, with M_sigma of size (N_sigma + N_h) x (N_sigma + N_h):

    [ Phi_sigma[occ] , C_sigma[occ] ]      <- physical rows: fixed orbitals + hidden coupling columns
    [ NN_sigma(x)                   ]      <- N_h hidden rows, output of a compact FFNN of the full configuration

Optional density Jastrow exp(1/2 sum_ij v_ij n_i n_j) (v symmetric, includes on-site Gutzwiller term).
All parameters real; log psi is complex only through the sign (0 or i*pi).
"""
import numpy as np
import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)


def init_params(key, n, n_up, n_dn, nh, width, orb_up, orb_dn, scale=1e-2, jastrow=True):
    k = jax.random.split(key, 4)
    nin = 2 * n
    nout = nh * (n_up + nh) + nh * (n_dn + nh)
    p = {
        "orb_up": jnp.asarray(orb_up, dtype=jnp.float64),   # (n, n_up)
        "orb_dn": jnp.asarray(orb_dn, dtype=jnp.float64),
        "C_up": jnp.zeros((n, nh)),
        "C_dn": jnp.zeros((n, nh)),
        "W1": jax.random.normal(k[0], (nin, width)) / np.sqrt(nin),
        "b1": jnp.zeros((width,)),
        "W2": jax.random.normal(k[1], (width, width)) / np.sqrt(width),
        "b2": jnp.zeros((width,)),
        "W3": scale * jax.random.normal(k[2], (width, nout)) / np.sqrt(width),
        "b3": jnp.zeros((nout,)),
    }
    if jastrow:
        p["vj"] = jnp.zeros((n, n))
    return p


def hidden_rows(p, x, n, n_up, n_dn, nh):
    f = x.astype(jnp.float64)
    h = jnp.tanh(f @ p["W1"] + p["b1"])
    h = jnp.tanh(h @ p["W2"] + p["b2"])
    o = h @ p["W3"] + p["b3"]
    a = nh * (n_up + nh)
    up = o[..., :a].reshape(*o.shape[:-1], nh, n_up + nh)
    dn = o[..., a:].reshape(*o.shape[:-1], nh, n_dn + nh)
    eye = jnp.eye(nh)
    up = up + jnp.concatenate([jnp.zeros((nh, n_up)), eye], axis=1)
    dn = dn + jnp.concatenate([jnp.zeros((nh, n_dn)), eye], axis=1)
    return up, dn


def _occupied_rows(occ, orb, C, ns, n):
    idx = jnp.arange(n)
    key = jnp.where(occ > 0, n - idx, -1 - idx)       # occupied sites first, ascending site index
    order = jnp.argsort(-key)[:ns]
    return jnp.concatenate([orb[order], C[order]], axis=1)


def logpsi_single(p, x, n, n_up, n_dn, nh):
    x = x.astype(jnp.int32)
    lup, ldn = hidden_rows(p, x, n, n_up, n_dn, nh)
    dn_occ, up_occ = x[:n], x[n:]
    tu = _occupied_rows(up_occ, p["orb_up"], p["C_up"], n_up, n)
    td = _occupied_rows(dn_occ, p["orb_dn"], p["C_dn"], n_dn, n)
    su, lu = jnp.linalg.slogdet(jnp.concatenate([tu, lup], axis=0))
    sd, ld = jnp.linalg.slogdet(jnp.concatenate([td, ldn], axis=0))
    lp = lu + ld
    if "vj" in p:
        dens = (dn_occ + up_occ).astype(jnp.float64)
        v = 0.5 * (p["vj"] + p["vj"].T)
        lp = lp + 0.5 * dens @ v @ dens
    sgn = su * sd
    return lp + jnp.where(sgn < 0, 1j * jnp.pi, 0.0)


def make_logpsi(n, n_up, n_dn, nh):
    f = lambda p, x: logpsi_single(p, x, n, n_up, n_dn, nh)
    return f, jax.vmap(f, in_axes=(None, 0))


def plane_wave_orbitals(lx, ly, n_elec, axes=("P", "P")):
    """Real orbitals from the lowest free tight-binding states. Periodic: cos/sin combinations of
    plane waves (degenerate shells filled by the +k/-k pair, which spans the same real subspace).
    Returns (n_sites, n_elec), site index i = x*ly + y."""
    n = lx * ly
    if axes == ("O", "O"):
        hx = np.diag(np.ones(lx - 1), 1); hx = hx + hx.T
        hy = np.diag(np.ones(ly - 1), 1); hy = hy + hy.T
        H = -(np.kron(hx, np.eye(ly)) + np.kron(np.eye(lx), hy))
        w, v = np.linalg.eigh(H)
        return w, v[:, :n_elec]
    ks = [(2 * np.pi * a / lx, 2 * np.pi * b / ly) for a in range(lx) for b in range(ly)]
    pos = [(x, y) for x in range(lx) for y in range(ly)]
    eps = np.array([-2 * np.cos(kx) - 2 * np.cos(ky) for kx, ky in ks])
    order = np.argsort(eps, kind="stable")
    cols = []
    used = set()
    for m in order:
        if len(cols) >= n_elec:
            break
        kx, ky = ks[m]
        if m in used:
            continue
        c = np.array([np.cos(kx * x + ky * y) for x, y in pos])
        s = np.array([np.sin(kx * x + ky * y) for x, y in pos])
        # partner -k
        partner = None
        for m2, (kx2, ky2) in enumerate(ks):
            if m2 != m and np.isclose((kx + kx2) % (2 * np.pi), 0) and np.isclose((ky + ky2) % (2 * np.pi), 0):
                partner = m2
        if np.linalg.norm(s) < 1e-10 or partner is None:
            cols.append(c / np.linalg.norm(c))
            used.add(m)
        else:
            cols.append(c / np.linalg.norm(c))
            if len(cols) < n_elec:
                cols.append(s / np.linalg.norm(s))
            used.add(m); used.add(partner)
    V = np.stack(cols, axis=1)
    # orthonormalize (degenerate shells)
    Q, _ = np.linalg.qr(V)
    return eps[order], Q[:, :n_elec]
