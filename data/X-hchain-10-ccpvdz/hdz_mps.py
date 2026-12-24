"""Hydrogen chain with several orbitals per atom as a matrix product state: log psi (flax) and its exact local energy.

build_model(instance): log psi(x) for the verifier's configurations x (n down occupations, then n up).
make_kernel(model, instance): <x|H|psi>/<x|psi>, summed over every connected configuration, for the verifier's --kernel.

The state is a chain over the spin orbitals up_0 dn_0 up_1 dn_1 ... in the verifier's orbital order. Each bond carries the
electrons N and the spin Z = N_up - N_dn to its left, and their mirror symmetry g (1: odd in x, 2: odd in y).

Parameters (pack_dz.py writes them)
  A        flat                                the blocks, row by row
  at       [site, occupied, N, Z + z0, g, 3]   start of the block in A, its rows and its columns (0, 0, 0: no such block)
  D        largest number of rows or columns, as the length of this array
  sym      [orbital]                           mirror symmetry
  h, V, e0                                     one-electron integrals, two-electron integrals (pq|rs) packed by their
                                               eightfold symmetry, nuclear repulsion

Kernel. H changes two or four occupations. A configuration with flips at i < j < k < l has the amplitude L2[i, j] . R2[k, l]:
left and right vectors that meet just left of site k. Sweeping k along the chain keeps every pair (i, j) once."""
import flax.linen as nn
import jax
import jax.numpy as jnp
import numpy as np

# kinds of flips: 0 up removed, 1 down removed, 2 up added, 3 down added; their change of (N, Z)
KN, KZ = np.array([-1, -1, 1, 1]), np.array([-1, 1, 1, -1])
# pairs of kinds on the left, and the kinds one of the two flips on the right can have
PAIRS = [(0, 0, (2,)), (1, 1, (3,)), (0, 1, (2, 3)), (2, 2, (0,)), (3, 3, (1,)), (2, 3, (0, 1)),
         (0, 2, (0, 1, 2, 3)), (1, 3, (0, 1, 2, 3)), (0, 3, (2, 1)), (1, 2, (3, 0))]
KBATCH = 64                                                       # samples contracted at once: bounds the memory


def chain(x):
    """Occupations in chain order, charges left of every bond, and the sign that reorders the creation operators."""
    n = x.shape[-1] // 2
    x = (x > 0.5).astype(jnp.int32)
    dn, up = x[..., :n], x[..., n:]
    o = jnp.stack([up, dn], -1).reshape(x.shape[:-1] + (2 * n,))
    sign = 1.0 - 2.0 * (jnp.sum(dn * jnp.cumsum(up, -1), -1) % 2)
    return n, o, sign


def charges(o, sym):
    """N, Z, g left of bonds 0 .. 2n, along axis 0."""
    z = jnp.where(jnp.arange(o.shape[0]) % 2 == 0, 1, -1).reshape((-1,) + (1,) * (o.ndim - 1))
    s = jnp.repeat(sym, 2).reshape(z.shape)
    pad = lambda a: jnp.concatenate([jnp.zeros_like(a[:1]), a])
    g = (jnp.cumsum(o * (s & 1), 0) % 2) + 2 * (jnp.cumsum(o * (s >> 1), 0) % 2)
    return pad(jnp.cumsum(o, 0)), pad(jnp.cumsum(o * z, 0)), pad(g)


def blocks(A, at, D, j, occ, N, Z, g):
    """The blocks right of bond j for the charges N, Z, g to its left, zero padded to D x D."""
    z0 = at.shape[3] // 2
    ok = (N >= 0) & (N < at.shape[2]) & (Z >= -z0) & (Z <= z0)
    t = at[j, occ, jnp.clip(N, 0, at.shape[2] - 1), jnp.clip(Z + z0, 0, 2 * z0), g] * ok[..., None]
    o, r, c = t[..., 0, None, None], t[..., 1, None, None], t[..., 2, None, None]
    i, k = jnp.arange(D)[:, None], jnp.arange(D)[None, :]
    inside = (i < r) & (k < c)
    return jnp.where(inside, A[jnp.where(inside, o + i * c + k, 0)], 0.0)


class SpinOrbitalMPS(nn.Module):
    @nn.compact
    def __call__(self, x):
        A, at, sym, D = (jnp.asarray(self.get_variable("params", k)) for k in ("A", "at", "sym", "D"))
        x = jnp.asarray(x)
        _, o, sign = chain(x.reshape(-1, x.shape[-1]))
        o = o.T
        N, Z, g = charges(o, sym)
        D, m = D.shape[0], o.shape[0]

        def step(c, i):
            l, lg = c
            y = jnp.einsum("bi,bij->bj", l, blocks(A, at, D, i, o[i], N[i], Z[i], g[i]))
            p = jnp.max(jnp.abs(y), 1) + 1e-300
            return (y / p[:, None], lg + jnp.log(p)), None

        l = jnp.zeros((o.shape[1], D)).at[:, 0].set(1.0)
        (l, lg), _ = jax.lax.scan(step, (l, jnp.zeros(o.shape[1])), jnp.arange(m))
        a = sign * l[:, 0]
        return (lg + jnp.log(jnp.abs(a) + 1e-300) + 1j * jnp.pi * (a < 0)).reshape(x.shape[:-1])


def build_model(instance=None):
    return SpinOrbitalMPS()


def eri(V, p, q, r, s):
    t = lambda a, b: jnp.maximum(a, b) * (jnp.maximum(a, b) + 1) // 2 + jnp.minimum(a, b)
    return V[t(t(p, q), t(r, s))]


def local_energy(P, x, nu, nd):
    """One configuration; nu and nd electrons with spin up and down."""
    A, at, sym, h, V = (jnp.asarray(P[k]) for k in ("A", "at", "sym", "h", "V"))
    n, o, _ = chain(x)
    m, D = 2 * n, P["D"].shape[0]
    N, Z, g = charges(o, sym)
    site = jnp.arange(m)
    orb, spin, gs = site // 2, site % 2, jnp.repeat(sym, 2)
    kind = 2 * (1 - o) + spin
    fN, fZ = jnp.asarray(KN)[kind], jnp.asarray(KZ)[kind]
    f = o.astype(jnp.float64)
    before = jnp.cumsum(o) - o                                    # electrons left of each site
    upto = jnp.cumsum(o)
    par = lambda i, j: 1.0 - 2.0 * ((before[j] - upto[i]) % 2)    # sign of the electrons strictly between i and j
    zs = jnp.where(o == 1, 1.0, -1.0)

    def mat(j, occ, a, b, c):                                     # block(s) right of bond j, for left charges a, b, c
        return blocks(A, at, D, j, occ, a, b, c)

    # mean field of the electrons in x
    occ_orb = lambda k, c: jnp.nonzero((kind == k), size=c)[0]
    pos = [occ_orb(0, nu), occ_orb(1, nd), occ_orb(2, n - nu), occ_orb(3, n - nd)]
    el = jnp.concatenate(pos[:2])
    J = lambda p, q: jnp.sum(eri(V, p[..., None], q[..., None], orb[el], orb[el]), -1)
    J_all = J(orb[:, None], orb[None, :])
    oe = orb[el][None, :, None]
    K = eri(V, orb[:, None, None], oe, oe, orb[None, None, :]) * (spin[el][None, :, None] == spin[:, None, None])
    F = h[orb[:, None], orb[None, :]] + J_all - jnp.sum(K, 1)   # for flips i, j; the terms of i and j themselves cancel
    diag = P["e0"] + 0.5 * jnp.sum(f * (h[orb, orb] + jnp.diagonal(F)))
    single = F * (o[:, None] != o[None, :]) * (spin[:, None] == spin[None, :]) * (gs[:, None] == gs[None, :])

    # right vectors: R0 for x, R1[l] with the flip at l, in the space left of bond b
    def back(c, b):
        R0, R1 = c
        own = b == site
        M = mat(b, jnp.where(own, 1 - o[b], o[b]), N[b] - fN, Z[b] - fZ, g[b] ^ gs)
        r1 = jnp.einsum("lij,lj->li", M, jnp.where(own[:, None], R0, R1)) * (site >= b)[:, None]
        r0 = mat(b, o[b], N[b], Z[b], g[b]) @ R0
        return (r0, r1), R1                                       # R1 as it stands right of site b
    e0 = jnp.zeros(D).at[0].set(1.0)
    _, R1 = jax.lax.scan(back, (e0, jnp.zeros((m, D))), site, reverse=True)

    left, right = [], []
    for a, b, ks in PAIRS:
        if a == b:
            i, j = np.triu_indices(len(pos[a]), 1)
            i, j = pos[a][i], pos[a][j]
        else:
            i, j = (jnp.repeat(pos[a], len(pos[b])), jnp.tile(pos[b], len(pos[a])))
        left.append((jnp.minimum(i, j), jnp.maximum(i, j)))
        right.append(jnp.concatenate([pos[k] for k in ks]))

    def coupling(i, j, k, l):                                     # i < j < k < l
        pi, pj, pk, pl = orb[i], orb[j], orb[k], orb[l]
        s = lambda a, b: spin[a] == spin[b]
        ij, ik, il = (s(i, j) & s(k, l)), (s(i, k) & s(j, l)), (s(i, l) & s(j, k))
        a, b = o[i] == o[j], o[i] == o[k]
        c1 = jnp.where(a, 0.0, jnp.where(b, 1.0, -1.0)) * ij      # (ij|kl)
        c2 = jnp.where(a, -1.0, jnp.where(b, 0.0, 1.0)) * ik      # (ik|jl)
        c3 = jnp.where(a, 1.0, jnp.where(b, -1.0, 0.0)) * il      # (il|jk)
        return c1 * eri(V, pi, pj, pk, pl) + c2 * eri(V, pi, pk, pj, pl) + c3 * eri(V, pi, pl, pj, pk)

    def fwd(c, inp):
        L0, L1, L2, E = c
        k, R1k = inp
        # the right flip pair (k, l), left of site k
        M = mat(k, jnp.full(m, 1 - o[k]), N[k] - fN[k] - fN, Z[k] - fZ[k] - fZ, g[k] ^ gs[k] ^ gs)
        R2 = jnp.einsum("lij,lj->li", M, R1k) * ((site > k) * zs[k] * par(k, site))[:, None]
        r1 = mat(k, 1 - o[k], N[k] - fN[k], Z[k] - fZ[k], g[k] ^ gs[k]) @ jnp.where(k == m - 1, e0, R0s[k + 1])
        E = E + jnp.sum((L1 @ r1) * single[:, k] * par(site, k) * (site < k))
        new = jnp.einsum("li,lij->lj", L1, mat(k, jnp.full(m, 1 - o[k]), N[k] + fN, Z[k] + fZ, g[k] ^ gs))
        new = new * (zs * par(site, k))[:, None]
        out = []
        for (i, j), l, v, (a, b, _) in zip(left, right, L2, PAIRS):
            gp = gs[i] ^ gs[j]
            C = coupling(i[:, None], j[:, None], k, l[None, :]) * (gp[:, None] == (gs[k] ^ gs[l])[None, :]) * (l > k)[None, :]
            C = C * ((fN[k] + fN[l] == -KN[a] - KN[b]) & (fZ[k] + fZ[l] == -KZ[a] - KZ[b]))[None, :]
            E = E + jnp.sum((C @ R2[l]) * v)
            T = mat(k, jnp.full(4, o[k]), N[k] + KN[a] + KN[b], Z[k] + KZ[a] + KZ[b], g[k] ^ jnp.arange(4))
            w = sum((v * (gp == q)[:, None]) @ T[q] for q in range(4))
            out.append(jnp.where((j == k)[:, None], new[i], w))
        L1 = jnp.einsum("li,lij->lj", L1, mat(k, jnp.full(m, o[k]), N[k] + fN, Z[k] + fZ, g[k] ^ gs))
        L1 = L1.at[k].set(L0 @ mat(k, 1 - o[k], N[k], Z[k], g[k]))
        L0 = L0 @ mat(k, o[k], N[k], Z[k], g[k])
        return (L0, L1, out, E), None

    def back0(r, b):
        return mat(b, o[b], N[b], Z[b], g[b]) @ r, mat(b, o[b], N[b], Z[b], g[b]) @ r
    _, R0s = jax.lax.scan(back0, e0, site, reverse=True)
    c = (e0, jnp.zeros((m, D)), [jnp.zeros((i.shape[0], D)) for i, _ in left], 0.0)
    (L0, _, _, E), _ = jax.lax.scan(fwd, c, (site, R1))
    return diag + jnp.where(L0[0] == 0, 0.0, E / jnp.where(L0[0] == 0, 1.0, L0[0]))


def make_kernel(model, instance):
    nu, nd = int(instance["params"]["N_up"]), int(instance["params"]["N_dn"])

    def e_loc(variables, x):
        x = jnp.asarray(x)
        return jax.lax.map(lambda y: local_energy(variables["params"], y, nu, nd), x.reshape(-1, x.shape[-1]),
                           batch_size=KBATCH).reshape(x.shape[:-1])
    return e_loc
