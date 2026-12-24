"""An open hydrogen chain in a Gaussian basis as a matrix product state: log psi (flax) and its local energy.

build_model(instance): log psi(x) for the verifier's configurations x (n down occupations, then n up).
make_kernel(model, instance): the local energy <x|H|psi>/<x|psi>, contracted exactly with the Hamiltonian as a matrix
product operator; the verifier compares it with NetKet's sum over connected configurations.

Parameters (written by pack.py): AB[row, left, right] and AS, the state's large and small blocks; at[0 or 1, site, N_left -
site + a, N_up - N_dn + b, s], the row of AB or AS, s = 0 empty, 1 up, 2 down, 3 both (the last rows are zero: no such
block); the operator, whose bonds carry the charges G, in four parts by neutral (0) or charged (1) left and right
bond: W00, W01, W10, W11[site, row, w_left, w_right] and row00 ... row11[bra s, ket s, right charge], the row; e0, the nuclear repulsion.
Both are written in the order up_0 dn_0 up_1 dn_1 ...; NetKet's is dn_0 dn_1 ... up_0 up_1 ..., hence `order_sign`."""
import flax.linen as nn
import jax
import jax.numpy as jnp
import numpy as np

G = np.array([(0, 0), (1, 1), (1, -1), (-1, 1), (-1, -1), (2, 0), (2, 2), (2, -2), (-2, 0), (-2, 2), (-2, -2),
              (0, 2), (0, -2)])                                   # (dN, dZ) carried by the operator's bonds
NS, ZS = np.array([0, 1, 1, 2]), np.array([0, 1, -1, 0])          # electrons and N_up - N_dn of a site state
# SRC[bra s, ket s, right charge] = left charge (len(G): none); right charge = left charge + bra - ket
SRC = np.full((4, 4, len(G)), len(G), np.int32)
# B0[bra s, right charge]: the one ket s whose left charge is neutral (4: none)
B0 = np.full((4, len(G)), 4, np.int32)
for a in range(4):
    for b in range(4):
        for r, (gn, gz) in enumerate(G):
            for l, (hn, hz) in enumerate(G):
                if gn == hn + NS[a] - NS[b] and gz == hz + ZS[a] - ZS[b]:
                    SRC[a, b, r] = l
                    if l == 0:
                        B0[a, r] = b
SRC1 = np.where((SRC == 0) | (SRC == len(G)), len(G) - 1, SRC - 1)  # among the charged ones; the last is zero


def split(x):
    n = x.shape[-1] // 2
    x = (x > 0.5).astype(jnp.int32)
    dn, up = x[:, :n], x[:, n:]
    s = up + 2 * dn
    nl = jnp.cumsum(up + dn, 1) - (up + dn)                       # electrons left of each site
    zl = jnp.cumsum(up - dn, 1) - (up - dn)
    order_sign = 1.0 - 2.0 * (jnp.sum(dn * jnp.cumsum(up, 1), 1) % 2)
    return n, s, nl, zl, order_sign


def rows(at, i, nl, zl):
    """Rows of AB and AS for the left sector (nl, zl) at site i and every s: two arrays (..., 4)."""
    _, _, a, b, _ = at.shape
    u, v = nl - i + a // 2, zl + b // 2
    ok = (u >= 0) & (u < a) & (v >= 0) & (v < b)
    r = at[:, i, jnp.clip(u, 0, a - 1), jnp.clip(v, 0, b - 1)]
    return jnp.where(ok[None, ..., None], r, jnp.max(at, (1, 2, 3, 4)).reshape((2,) + (1,) * (ok.ndim + 1)))


class ChainMPS(nn.Module):
    @nn.compact
    def __call__(self, x):
        AB, AS, at = (self.get_variable("params", k) for k in ("AB", "AS", "at"))
        x = jnp.asarray(x)
        lead = x.shape[:-1]
        n, s, nl, zl, sign = split(x.reshape(-1, x.shape[-1]))
        m, D, d, B = n // 2, AB.shape[-1], AS.shape[-1], s.shape[0]
        r = jax.vmap(lambda i, a, b: rows(at, i, a, b), (0, 1, 1), 2)(jnp.arange(n), nl, zl)      # part, batch, site, s
        r = jnp.take_along_axis(r, s[None, :, :, None], 3)[..., 0]
        e = jnp.zeros((B, D)).at[:, 0].set(1.0)

        def step(c, i):                                           # both halves at once, towards the middle
            l, h, g = c
            j = n - 1 - i
            # products written out: XLA on a CPU is four times slower at many small matrix products
            y = jnp.sum(AS[r[1, :, i]] * l[:, :d, None], 1)
            l = jnp.sum(AB[r[0, :, i]] * l[:, :, None], 1) + jnp.pad(y, ((0, 0), (0, D - d)))
            y = jnp.sum(AS[r[1, :, j]] * h[:, None, :d], 2)
            h = jnp.sum(AB[r[0, :, j]] * h[:, None, :], 2) + jnp.pad(y, ((0, 0), (0, D - d)))
            p = jnp.max(jnp.abs(l), 1) + 1e-300
            q = jnp.max(jnp.abs(h), 1) + 1e-300
            return (l / p[:, None], h / q[:, None], g + jnp.log(p) + jnp.log(q)), None

        (l, h, g), _ = jax.lax.scan(step, (e, e, jnp.zeros(B)), jnp.arange(m))
        amp = sign * jnp.sum(l * h, 1)
        out = g + jnp.log(jnp.abs(amp) + 1e-300) + 1j * jnp.pi * (amp < 0)
        return out.reshape(lead)


def build_model(instance=None):
    return ChainMPS()


KBATCH = 128                                                      # samples contracted at once: bounds the memory


def make_kernel(model, instance):
    def block(variables, x):
        P = variables["params"]
        AB, AS, at = P["AB"], P["AS"], P["at"]
        n, s, nl, zl, _ = split(jnp.asarray(x))
        B, D, w0, w1, g1 = s.shape[0], AB.shape[-1], P["W00"].shape[-1], P["W11"].shape[-1], len(G) - 1
        gn, gz, ns = jnp.asarray(G[:, 0]), jnp.asarray(G[:, 1]), jnp.asarray(NS)
        src1, b0 = jnp.asarray(SRC1), jnp.asarray(B0)
        c = jnp.arange(g1 + 1)
        r00, r01, r10, r11 = P["row00"], P["row01"], P["row10"], P["row11"]
        row0 = jnp.concatenate([r00, r00[:, :1] * 0 + jnp.max(r00)], 1), jnp.concatenate([r01, r01[:, :1] * 0 + jnp.max(r01)], 1)
        ib = jnp.arange(B)
        hold = jax.lax.optimization_barrier                       # compute these once, before the sums that use them

        def step(carry, i):
            # l: the state alone; L0[batch, w, D]: neutral bonds of the operator; L1[batch, charge, w, D]: charged
            l, L0, L1 = carry
            a = s[:, i]
            nk, zk = nl[:, i, None] - gn, zl[:, i, None] - gz     # the ket's left sector for each charge
            rb, rs = rows(at, i, nk, zk)
            d = AS.shape[-1]
            wide = lambda y: jnp.pad(y, ((0, 0),) * (y.ndim - 1) + ((0, D - d),))
            Mb, Ms = AB[rb], AS[rs]                               # batch, charge, ket s, D, D: large and small blocks
            l = jnp.sum(Mb[ib, 0, a] * l[:, :, None], 1) + wide(jnp.sum(Ms[ib, 0, a] * l[:, :d, None], 1))
            sg = 1.0 - 2.0 * (((ns[a][:, None] - ns) % 2)[:, None, :] * (nk % 2)[:, :, None])
            # sums written out: XLA on a CPU is several times slower at many small matrix products
            V0 = (jnp.sum(L0[:, None, :, :, None] * Mb[:, 0, :, None], 3)                  # batch, s, w, D
                  + wide(jnp.sum(L0[:, None, :, :d, None] * Ms[:, 0, :, None], 3))) * sg[:, 0, :, None, None]
            V1 = (jnp.sum(L1[:, :, None, :, :, None] * Mb[:, 1:, :, None], 4)              # batch, charge, s, w, D
                  + wide(jnp.sum(L1[:, :, None, :, :d, None] * Ms[:, 1:, :, None], 4))) * sg[:, 1:, :, None, None]
            V0, V1 = hold((V0, V1))
            V0 = jnp.concatenate([V0, jnp.zeros_like(V0[:, :1])], 1)
            V1 = jnp.concatenate([V1, jnp.zeros_like(V1[:, :1])], 1)
            V1 = V1[ib[:, None, None], src1[a], jnp.arange(4)[None, :, None]]             # batch, s, right charge, w, D
            k0 = b0[a]                                                                    # batch, right charge
            W00, W01 = P["W00"][i, row0[0][a, k0[:, 0], 0]], P["W01"][i, row0[1][a[:, None], k0[:, 1:], c[1:]]]
            W10, W11 = P["W10"][i, r10[a][:, :, 0]], P["W11"][i, r11[a][:, :, 1:]]
            Va, Vb = V0[ib, k0[:, 0]], V0[ib[:, None], k0[:, 1:]]
            W00, W01, W10, W11, V1, Va, Vb = hold((W00, W01, W10, W11, V1, Va, Vb))
            L0 = (jnp.sum(W00[..., None] * Va[:, :, None], 1)
                  + jnp.sum(W10[..., None] * V1[:, :, 0, :, None], (1, 2)))
            L1 = (jnp.sum(W01[..., None] * Vb[:, :, :, None], 2)
                  + jnp.sum(W11[..., None] * V1[:, :, 1:, :, None], (1, 3)))
            k = jnp.max(jnp.abs(l), 1) + 1e-300
            return (l / k[:, None], L0 / k[:, None, None], L1 / k[:, None, None, None]), None

        l = jnp.zeros((B, D)).at[:, 0].set(1.0)
        L0 = jnp.zeros((B, w0, D)).at[:, 0, 0].set(1.0)
        (l, L0, _), _ = jax.lax.scan(step, (l, L0, jnp.zeros((B, g1, w1, D))), jnp.arange(n))
        return P["e0"] + L0[:, 0, 0] / l[:, 0]

    def e_loc(variables, x):
        n = int(x.shape[0])                                       # fixed batch: the verifier exports with 512
        k = -(-n // KBATCH)
        x = jnp.concatenate([x, jnp.repeat(x[:1], k * KBATCH - n, 0)])
        return jax.lax.map(lambda y: block(variables, y), x.reshape(k, KBATCH, -1)).reshape(-1)[:n]
    return e_loc
