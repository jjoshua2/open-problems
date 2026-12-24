

def _pairs(v):
    """Sum over the first axis in pairs: the rounding error grows with log2 of the number of terms, not with the number."""
    while v.shape[0] > 1:
        k = v.shape[0]//2; w = v[:k]+v[k:2*k]
        v = w if v.shape[0] % 2 == 0 else jnp.concatenate([w, v[2*k:]])
    return v[0]


def _mm(a, b):
    """a@b, with the sums taken in pairs."""
    if a.ndim == 1: return _pairs(a[:, None]*b)
    return _pairs(jnp.moveaxis(a[..., None]*b[..., None, :, :], -2, 0))


def _sum(v, axis=None): return _pairs(v.ravel() if axis is None else jnp.moveaxis(v, axis, 0))

# The same function in deviation form. Most hidden units sit near a fixed value; carried in full, their rounding errors add up
# to about 2e-14 in log|psi|, which finite differences with step 1e-4 turn into 2e-4 hartree. Here every unit is carried as its
# deviation from a stored reference, and whatever depends on references and parameters alone is folded into constants
# (`dev`, made once per instance by pack_cell.py). The result equals logpsi up to a constant and rounding.

def _dt(du, a):
    """tanh(u0 + du) - tanh(u0) with a = exp(2 u0): sums of positive terms only, so no digits are lost."""
    return 2.*a*jnp.expm1(2.*du)/((1.+a)*(1.+a*jnp.exp(2.*du)))


def dev_constants(p, c, r):
    """r: reference pre-activations u0, v0 (list per layer), a0 (list per layer, by atom) and l0."""
    j = p["jas"]; D = p["ec"]["w"].shape[1]
    o = dict(E0=jnp.einsum("kd,ad,de->ake", p["en"], _lin(p["ec"], c), p["e0"]["w"]), b0=p["e0"]["b"]-r["u0"], t0=jnp.exp(2*r["u0"]), lay=[])
    h0 = jnp.tanh(r["u0"])
    for q, v0, a0 in zip(p["lay"], r["v0"], r["a0"]):
        W = [q["m1"]["w"][i*D:(i+1)*D] for i in range(4)]; U = [q["at"]["w"][i*D:(i+1)*D] for i in range(3)]; ta, ty = jnp.tanh(a0), jnp.tanh(v0)
        o["lay"].append(dict(h0=h0, Ms=jnp.einsum("kd,d,de->ke", q["A_s"], _lin(q["B_s"], h0), W[1]), Mo=jnp.einsum("kd,d,de->ke", q["A_o"], _lin(q["B_o"], h0), W[2]),
            N0=jnp.einsum("kd,d,de->ke", q["nat"], h0, U[0]), n0=q["nat"]*h0, ca=c@U[2]+q["at"]["b"]-a0, ta=jnp.exp(2*a0),
            Ma=jnp.einsum("kd,ad,de->ake", q["Aat"], ta, W[3]), cu=h0@W[0]+q["m1"]["b"]-v0, ty=jnp.exp(2*v0)))
        h0 = h0 + _lin(q["m2"], ty)
    o.update(cl=_lin(j["l1"], h0)-r["l0"], tl=jnp.exp(2*r["l0"]), amp=p["orb"]["a"]+jnp.einsum("kmsd,d->kms", p["orb"]["w"], h0))
    b = lambda v: jnp.broadcast_to(v, (c.shape[0], v.shape[0]))
    o["ja"] = jnp.exp(2*_lin(j["a1"], jnp.concatenate([b(p["ref"]["n"]), b(p["ref"]["m"]), c], -1)))
    return o


def logpsi_dev(p, g, v, x, probe=None):
    R, L = g["R"], g["L"]; ne = R.shape[0]; nu = ne//2; x = x.reshape(ne, 3); D = p["ec"]["w"].shape[1]
    ren2 = jnp.sum((x[:, None]-R[None])**2, -1); ree2 = jnp.sum((x[:, None]-x[None])**2, -1)
    up = np.arange(ne) < nu; same = (up[:, None] == up[None]) & ~np.eye(ne, dtype=bool); opp = up[:, None] != up[None]
    fen = _rbf(g["ien"], ren2); fee = _rbf(g["iee"], ree2); fs = fee*same[..., None]; fo = fee*opp[..., None]; fae = jnp.swapaxes(fen, 0, 1)
    flat = lambda f, M: f.reshape(ne, -1)@M.reshape(-1, M.shape[-1])
    Fs, Fo, Fu, Fd = jnp.sum(fs, 1), jnp.sum(fo, 1), jnp.sum(fae[:, :nu], 1), jnp.sum(fae[:, nu:], 1)
    du = flat(fen, v["E0"])+v["b0"]; dh = _dt(du, v["t0"]); rec = [du]
    for q, k in zip(p["lay"], v["lay"]):
        W, U = q["m1"]["w"], q["at"]["w"]
        up_, dn_ = _msg(fae[:, :nu], q["nat"], dh[:nu]), _msg(fae[:, nu:], q["nat"], dh[nu:])
        da = (Fu+Fd)@k["N0"]+(up_+dn_)@U[:D]+((Fu-Fd)@k["n0"]+(up_-dn_))**2@U[D:2*D]+k["ca"]
        du = (dh@W[:D]+Fs@k["Ms"]+_msg(fs, q["A_s"], dh@q["B_s"]["w"])@W[D:2*D]+Fo@k["Mo"]+_msg(fo, q["A_o"], dh@q["B_o"]["w"])@W[2*D:3*D]
              +(flat(fen, k["Ma"])+k["cu"])+_msg(fen, q["Aat"], _dt(da, k["ta"]))@W[3*D:])
        rec += [da, du]; dh = dh+_dt(du, k["ty"])@q["m2"]["w"]
    j = p["jas"]; ref = p["ref"]; dl = dh@j["l1"]["w"]+v["cl"]; rec.append(dl)
    if probe: return rec
    J = _sum(_dt(dl, v["tl"])*j["l2"])
    n1 = jnp.sum(fen[:nu], 0)@j["an"]; n2 = jnp.sum(fen[nu:], 0)@j["an"]
    J = J + _sum(_dt((n1+n2-ref["n"])@j["a1"]["w"][:D]+((n1-n2)**2-ref["m"])@j["a1"]["w"][D:2*D], v["ja"])*j["a2"]) + .5*_sum(fs*j["ee_s"]+fo*j["ee_o"])
    iu = np.triu_indices(ne, 1); ree = jnp.sqrt(ree2[iu]); s = same[iu]
    J = J + _sum(jnp.exp(g["en"]*jnp.sqrt(ren2)))*g["ien1"] - _sum(s*jnp.exp(g["s"]*ree)*g["is1"] + (1-s)*jnp.exp(g["o"]*ree)*g["io1"])
    o = p["orb"]; e = jnp.exp(g["z"][..., None, None]*jnp.sqrt(ren2+.25))
    amp = v["amp"][..., None]+jnp.moveaxis((dh@o["w"].reshape(-1, D).T).reshape(ne, *o["a"].shape), 0, -1)
    chi = jnp.sum(e*(amp[..., None]+g["amc"][..., None, :]), 2)
    G = jnp.sum(_mm(_mm(chi[:, :, :nu], L), jnp.swapaxes(chi[:, :, nu:], -1, -2)), 1)*(1.+jnp.moveaxis(fee[:nu, nu:]@p["lam"]["p"].T, -1, 0))
    sg, ld = jnp.linalg.slogdet(G); ld = ld+p["mix"]; m = jax.lax.stop_gradient(jnp.max(ld)); tot = jnp.sum(sg*jnp.exp(ld-m))
    return jnp.sign(tot), jnp.log(jnp.abs(tot)) + m + J


def load_params(path):
    """npz with keys like 'lay/0/A_s' -> nested parameters."""
    out = {}
    for k, v in np.load(path).items():
        d = out; ks = k.split("/")
        for q in ks[:-1]: d = d.setdefault(q, {})
        d[ks[-1]] = v
    for d in (out, out.get("dev", {})):
        if "lay" in d: d["lay"] = [d["lay"][str(i)] for i in range(len(d["lay"]))]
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
        return jax.vmap((lambda y: logpsi_dev(p, g, p["dev"], y)) if "dev" in p else (lambda y: logpsi(p, g, y)))(x)
    return apply
