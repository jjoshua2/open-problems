"""Conditioned fermion circuit on a stripe, log psi in double precision for the QMBL verifier.
--state jax:state.py:build --params state.npz        x: occupations (batch, 2 L), down spins first, site i = x * ly + y.

psi(x) = J(x) det[ B(x) E(x) Phi ] on the occupied spin orbitals. Phi holds the propagated stripe orbitals with moments in the plane. E(x) is a local gate:
a field, a spin-mixing term and hops to the four neighbours whose strengths are read off x around each site. B(x) hops up to four sites away; its on-site and
neighbour parts depend on the occupations at both ends. J has pair factors and a table over a site and its neighbours. All tables are shared by every site.
Setting the neighbour dependence, the spin mixing, the conditioned hops and kap to zero gives the onsite propagator backflow of Liu and Zhang, arXiv:2612.11302."""
import numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
RANGE = 4                                                        # of the outer hopping, in steps along the bonds

def slots(lx, ly, r):
    """displacements within r steps, nearest first; slot 0 is the site itself, 1 to 4 its neighbours"""
    o = {}
    for a in range(-lx // 2, lx // 2 + 1):
        for c in range(-ly // 2, ly // 2 + 1):
            k, m = (a % lx, c % ly), abs(a) + abs(c)
            if m <= r and (k not in o or m < o[k][0]): o[k] = (m, abs(a), a, c)
    return [k for k, _ in sorted(o.items(), key=lambda t: t[1])]

def build(instance):
    lx, ly = map(int, instance["lattice"].split("-")[1].split("x")); L = lx * ly; N = 2 * int(instance["params"]["Nf"]); x, y = np.divmod(np.arange(L), ly)
    site = lambda a, c: (a % lx) * ly + c % ly; nn = np.stack([site(x, y + 1), site(x, y - 1), site(x + 1, y), site(x - 1, y)], 1); disp = slots(lx, ly, RANGE)
    near = jnp.asarray(np.stack([site(x + a, y + c) for a, c in disp[:5]], 1)); slot = np.full((L, L), len(disp))
    for k, (a, c) in enumerate(disp): slot[np.arange(L), site(x + a, y + c)] = k
    def one(p, n):
        dn, up = n[:L].astype(jnp.int32), n[L:].astype(jnp.int32); q, s = up + dn - 1.0, (up - dn) * 1.0; d = q * q; paired = up * dn
        hop0 = jnp.append(p["b"], 0.0)[slot]; rows = []; J = 0.0
        for t, z in ((0, up + 2 * dn), (1, dn + 2 * up)):         # each spin reads x with itself as "up": 0 empty, 1 own spin, 2 other spin, 3 both
            zn = z[nn]; star = z + zn @ np.array([4, 16, 64, 256]); own, other = p["Phi"][t * L:(t + 1) * L], p["Phi"][(1 - t) * L:(2 - t) * L]
            if t == 0: J = p["ja"][star].sum()
            W = own + (p["prof"] * p["fm"][star])[:, None] * other + sum(p["hop"][k, z, zn[:, k]][:, None] * own[nn[:, k]] for k in range(4))
            W = jnp.exp(p["f0"][star])[:, None] * W
            r = jnp.nonzero(z % 2, size=N // 2)[0]                  # sites holding an electron of this spin
            rows.append(hop0[r] @ W + sum(p["kap"][k, paired[r], z[near[r, k]]][:, None] * W[near[r, k]] for k in range(5)))
        sign, logabs = jnp.linalg.slogdet(jnp.concatenate(rows))
        return logabs + J + 0.5 * (q @ p["w"] @ q + s @ p["u"] @ s + d @ p["v"] @ d) + jnp.where(sign < 0, 1j * jnp.pi, 0.0)
    return lambda params, xs: jax.vmap(lambda n: one(params, n))(xs)
