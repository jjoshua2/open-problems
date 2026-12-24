"""One pairing wavefunction for hydrogen chains and sheets of any length and spacing.

psi(x) = exp(J) * sum_k det[ G^k(r_i_up, r_j_dn) ]

Every learned function depends on distances only and decays with them, and no parameter is tied to an atom's
index or to the number of atoms. One parameter set therefore defines a state for every N and every bond length.

  cusps     J holds the exact electron-electron and electron-proton cusps. Everything else is a smooth function
            of the squared distances, so it cannot disturb them.
  pairing   G^k_ij = sum_{m,I,J} chi^km_I(i) L^km_IJ chi^km_J(j) (1 + p^k(r_ij)). In channel 0, L starts as the
            projector on the occupied tight-binding levels (the metal, or with the Jastrow factor a Gutzwiller
            projected Fermi sea); a learned function of the atom distance is added in every channel.
  backflow  chi_I(i) = sum_s exp(-zeta_s d(r_iI)) (a + w.h_i + v.c_I), where h_i sees the other electrons.
"""
import jax, jax.numpy as jnp, numpy as np

DEF = dict(D=32, K=4, M=2, S=2, NR=10, layers=2)


def chain(n, R): return np.stack([np.zeros(n), np.zeros(n), R*np.arange(n)], 1)
def sheet(L, R): return np.array([[i*R, j*R, 0.] for i in range(L) for j in range(L)])


def init(key, cfg=DEF):
    D, K, M, S, NR = (cfg[k] for k in ("D", "K", "M", "S", "NR"))
    rng = np.random.default_rng(key)
    n = lambda *s, sc=1.: jnp.asarray(rng.normal(size=s)*sc)
    lin = lambda a, b, sc=1.: dict(w=n(a, b, sc=sc/np.sqrt(a)), b=n(b, sc=0.3*sc))
    lay = lambda: dict(A_s=n(NR, D, sc=.3), A_o=n(NR, D, sc=.3), B_s=lin(D, D), B_o=lin(D, D),
                       at=lin(3*D, D), Aat=n(NR, D, sc=.3), nat=n(NR, D, sc=.3),
                       m1=lin(4*D, D), m2=lin(D, D, sc=.3))
    ls = np.geomspace(0.35, 6., NR)
    return dict(
        rl=dict(ee=jnp.log(ls), en=jnp.log(ls), nn=jnp.log(np.geomspace(0.7, 8., NR))),
        env=lin(NR, D), en=n(NR, D, sc=.3), ec=lin(D, D), e0=lin(D, D),
        lay=[lay() for _ in range(cfg["layers"])],
        jas=dict(l1=lin(D, D), l2=n(D, sc=1e-3), a1=lin(3*D, D), a2=n(D, sc=1e-3), an=n(NR, D, sc=.3),
                 ee_s=n(NR, sc=1e-3), ee_o=n(NR, sc=1e-3)),
        cusp=dict(en=jnp.log(1.0)*jnp.ones(()), s=jnp.log(1.0)*jnp.ones(()), o=jnp.log(1.0)*jnp.ones(())),
        orb=dict(z=jnp.log(jnp.asarray(np.tile(np.geomspace(0.6, 1.1, S), (K, M, 1)))),
                 a=jnp.ones((K, M, S))/S + n(K, M, S, sc=.05), w=n(K, M, S, D, sc=.02), v=n(K, M, S, D, sc=.02)),
        lam=dict(c=n(K, M, NR, sc=.02), d=n(K, M, D, sc=.02), p=n(K, NR, sc=.01)),
        mix=jnp.zeros(K))


def _msg(f, A, h):
    """sum_{j,k} f_ijk A_kd h_jd, summed over j first (one matrix product)."""
    ni, nj, nk = f.shape
    t = jnp.swapaxes(f, 1, 2).reshape(ni*nk, nj)@h
    return jnp.sum(t.reshape(ni, nk, -1)*A, 1)


def _lin(p, x): return x@p["w"] + p["b"]
def _rbf(ib2, r2): return jnp.exp(1. - jnp.sqrt(r2[..., None]*ib2 + 1.))


def geometry(p, R):
    """Everything that does not depend on the electrons."""
    na = R.shape[0]
    d2 = jnp.sum((R[:, None]-R[None])**2, -1)
    off = 1.-jnp.eye(na)
    f = _rbf(jnp.exp(-2*p["rl"]["nn"]), d2)
    c = jnp.tanh(_lin(p["env"], jnp.einsum("ijk,ij->ik", f, off)))
    dmin = jnp.sqrt(jnp.min(d2 + 1e6*jnp.eye(na)))
    h = -jnp.exp(-(jnp.sqrt(d2+1e-12)/dmin-1.)*3.)*off
    _, V = jnp.linalg.eigh(jax.lax.stop_gradient(h))
    P = V[:, :na//2]@V[:, :na//2].T
    f0 = f.at[jnp.arange(na), jnp.arange(na)].set(1.)
    L = jnp.einsum("kmr,ijr->kmij", p["lam"]["c"], f0)
    dg = jnp.einsum("kmd,id->kmi", p["lam"]["d"], c)
    L = L + jnp.einsum("kmi,ij->kmij", dg, jnp.eye(na))
    L = L.at[:, 0].add(P)
    return dict(R=R, c=c, L=L, **constants(p, c))


def constants(p, c):
    """What logpsi needs from the parameters alone. Kept apart so that a state file can hold it (pack_cell.py)."""
    e = {k: jnp.exp(v) for k, v in p["cusp"].items()}; j = p["jas"]; ref = p.get("ref"); o = dict(
        ien=jnp.exp(-2*p["rl"]["en"]), iee=jnp.exp(-2*p["rl"]["ee"]), cc=_lin(p["ec"], c), z=-jnp.exp(p["orb"]["z"]),
        amc=jnp.einsum("kmsd,ad->kmsa", p["orb"]["v"], c), en=-e["en"], ien1=1/e["en"], s=-e["s"], is1=.25/e["s"], o=-e["o"], io1=.5/e["o"])
    if ref is not None:
        b = lambda v: jnp.broadcast_to(v, (c.shape[0], v.shape[0]))
        o["ta"] = jnp.tanh(_lin(j["a1"], jnp.concatenate([b(ref["n"]), b(ref["m"]), c], -1)))
    return o


def logpsi(p, g, x):
    """x: (3N,), spin-up electrons first. Returns (sign, log|psi|)."""
    R, c, L = g["R"], g["c"], g["L"]
    na = R.shape[0]; ne = na; nu = ne//2
    x = x.reshape(ne, 3)
    ren2 = jnp.sum((x[:, None]-R[None])**2, -1)
    dx = x[:, None]-x[None]
    eye = jnp.eye(ne)
    ree2 = jnp.sum(dx**2, -1)
    up = (jnp.arange(ne) < nu).astype(x.dtype)
    same = up[:, None]*up[None]+(1-up)[:, None]*(1-up)[None]
    opp = 1.-same; same = same-eye
    fen = _rbf(g["ien"], ren2); fee = _rbf(g["iee"], ree2)
    fs = fee*same[..., None]; fo = fee*opp[..., None]
    fae = jnp.swapaxes(fen, 0, 1)
    # electrons
    cc = g["cc"]
    h = jnp.tanh(_lin(p["e0"], _msg(fen, p["en"], cc)))
    for q in p["lay"]:
        ms = _msg(fs, q["A_s"], _lin(q["B_s"], h))
        mo = _msg(fo, q["A_o"], _lin(q["B_o"], h))
        nup = _msg(fae[:, :nu], q["nat"], h[:nu]); ndn = _msg(fae[:, nu:], q["nat"], h[nu:])
        at = jnp.tanh(_lin(q["at"], jnp.concatenate([nup+ndn, (nup-ndn)**2, c], -1)))
        ma = _msg(fen, q["Aat"], at)
        h = h + _lin(q["m2"], jnp.tanh(_lin(q["m1"], jnp.concatenate([h, ms, mo, ma], -1))))
    # Jastrow factor
    j = p["jas"]
    # `ref` (optional, constants) only shifts log|psi| by a constant: most hidden units sit near a fixed value, and
    # adding hundreds of them up would cost two digits of the finite differences the verifier takes
    ref = p.get("ref")
    t = jnp.tanh(_lin(j["l1"], h))
    J = jnp.sum((t if ref is None else t-ref["l"])@j["l2"])
    n1 = jnp.sum(fen[:nu], 0)@j["an"]; n2 = jnp.sum(fen[nu:], 0)@j["an"]
    t = jnp.tanh(_lin(j["a1"], jnp.concatenate([n1+n2, (n1-n2)**2, c], -1)))
    if ref is not None: t = t-g["ta"]
    J = J + jnp.sum(t@j["a2"])
    J = J + .5*jnp.sum(fs@j["ee_s"]) + .5*jnp.sum(fo@j["ee_o"])
    ren = jnp.sqrt(ren2)
    iu = np.triu_indices(ne, 1)
    ree = jnp.sqrt(ree2[iu]); s = same[iu]
    J = J + jnp.sum(jnp.exp(g["en"]*ren))*g["ien1"] - jnp.sum(s*jnp.exp(g["s"]*ree)*g["is1"] + (1-s)*jnp.exp(g["o"]*ree)*g["io1"])
    # pairing determinants
    o = p["orb"]
    d = jnp.sqrt(ren2 + .25)
    e = jnp.exp(g["z"][..., None, None]*d)                      # K M S i a
    amp = o["a"][..., None] + jnp.einsum("kmsd,id->kmsi", o["w"], h)      # K M S i
    chi = jnp.sum(e*(amp[..., None]+g["amc"][..., None, :]), 2)                # K M i a
    G = jnp.sum((chi[:, :, :nu]@L)@jnp.swapaxes(chi[:, :, nu:], -1, -2), 1)
    G = G*(1.+jnp.moveaxis(fee[:nu, nu:]@p["lam"]["p"].T, -1, 0))
    sg, ld = jnp.linalg.slogdet(G)
    ld = ld+p["mix"]
    m = jax.lax.stop_gradient(jnp.max(ld))
    tot = jnp.sum(sg*jnp.exp(ld-m))
    return jnp.sign(tot), jnp.log(jnp.abs(tot)) + m + J


def potential(x, R):
    x = x.reshape(-1, 3); ne = x.shape[0]; na = R.shape[0]
    iu = np.triu_indices(ne, 1); ia = np.triu_indices(na, 1)
    d = lambda a, b: jnp.sqrt(jnp.sum((a-b)**2, -1))
    return (-jnp.sum(1/d(x[:, None], R[None])) + jnp.sum(1/d(x[iu[0]], x[iu[1]])) + jnp.sum(1/d(R[ia[0]], R[ia[1]])))


def load_params(path):
    """npz with keys like 'lay/0/A_s' -> nested parameters."""
    out = {}
    for k, v in np.load(path).items():
        d = out; ks = k.split("/")
        for q in ks[:-1]: d = d.setdefault(q, {})
        d[ks[-1]] = v
    out["lay"] = [out["lay"][str(i)] for i in range(len(out["lay"]))]
    return out


def build(inst):
    """The verifier's entry point: (parameters, x of shape (batch, 3N) in bohr) -> (sign, log|psi|)."""
    n, R = inst["n_sites"], float(inst["params"]["R"])
    at = chain(n, R) if inst["model"] == "Hchain" else sheet(int(round(n**.5)), R)

    def apply(p, x):
        # `geo` (optional): everything that depends on the parameters and atoms alone, computed once for this instance by
        # pack_cell.py. Computed inside each compiled function, its last digits differ between two compilations; that
        # shifts every sample alike, and the verifier's finite differences pick it up.
        g = p["geo"] if "geo" in p else geometry(p, jnp.asarray(at, x.dtype))
        return jax.vmap(lambda y: logpsi(p, g, y))(x)
    return apply
