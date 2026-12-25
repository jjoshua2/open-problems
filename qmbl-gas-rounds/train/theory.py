"""A crystal state from the vibrations of its lattice, without any sampling.

For small displacements the state is a Gaussian, log psi = -1/2 sum_q u_q w(q) u_q, with  w(q) = 2 a |1 + M(q)|^2 + J(q):  J from the pair function and the
density waves, M from backflow. Its energy, 1/4 sum_q Tr (w + D / w), is lowest at w = sqrt(D), D the dynamical matrix. All exponents grow like sqrt(rs)."""

import numpy as np
from scipy.optimize import minimize
from scipy.special import erfc

from engine import *
from state import *


def dynamical(P, qs):
    """second derivatives of the Ewald energy of the lattice with vectors P (rows) in a uniform background, for waves qs"""
    d = len(P)
    V = abs(np.linalg.det(P))
    g = np.sqrt(np.pi) / V ** (1 / d)
    m = np.stack(np.meshgrid(*[np.arange(-9, 10)] * d, indexing='ij'), -1).reshape(-1, d)
    R = m @ P
    r = np.linalg.norm(R, axis=1)
    ok = (r > 1e-9) & (g * r < 6.5)
    R, r = R[ok], r[ok]
    G = m @ (2 * np.pi * np.linalg.inv(P).T)
    e, c = np.exp(-((g * r) ** 2)), 2 * g / np.sqrt(np.pi)
    f1 = -(erfc(g * r) / r**2 + c * e / r)
    f2 = 2 * erfc(g * r) / r**3 + 2 * c * e / r**2 + 2 * c * g * g * e
    nn = R[:, :, None] * R[:, None] / r[:, None, None] ** 2
    H = f2[:, None, None] * nn + (f1 / r)[:, None, None] * (np.eye(d) - nn)

    def waves(q):
        k = G + q
        kk = np.linalg.norm(k, axis=1)
        ok = (kk > 1e-9) & (kk < 13 * g)
        k, kk = k[ok], kk[ok]
        f = 4 * np.pi / V * np.exp(-(kk**2) / (4 * g * g)) / kk**2 if d == 3 else 2 * np.pi / V * erfc(kk / (2 * g)) / kk
        return np.einsum('g,ga,gb->ab', f, k, k)

    rest = waves(np.zeros(d))
    return np.array([(H * (1 - np.cos(R @ q))[:, None, None]).sum(0) + waves(q) - rest for q in qs])


def madelung(P):
    """classical energy per electron times rs"""
    d = len(P)
    V = abs(np.linalg.det(P))
    g = np.sqrt(np.pi) / V ** (1 / d)
    m = np.stack(np.meshgrid(*[np.arange(-9, 10)] * d, indexing='ij'), -1).reshape(-1, d)
    m = m[m.any(1)]
    r, k = np.linalg.norm(m @ P, axis=1), np.linalg.norm(m @ (2 * np.pi * np.linalg.inv(P).T), axis=1)
    s = (erfc(g * r) / r).sum() - 2 * g / np.sqrt(np.pi)
    if d == 3:
        s += (4 * np.pi / V * np.exp(-(k**2) / (4 * g * g)) / k**2).sum() - np.pi / (g * g * V)
    else:
        s += (2 * np.pi / V * erfc(k / (2 * g)) / k).sum() - 2 * np.sqrt(np.pi) / (g * V)
    return s / 2


def lattice_waves(c, P):
    """one wave of the cell for every vibration of the lattice P, as many as it has points in the cell (fewer than electrons if some sit between the sites)"""
    k = np.concatenate([np.zeros((1, c.dim)), np.stack([c.k, -c.k], 1).reshape(-1, c.dim)])
    f = k @ P.T / (2 * np.pi)  # a wave is known by its phases along the lattice vectors
    seen, out = set(), []
    for t, v in zip(np.round(f % 1 % 1, 6).tolist(), k):
        t = tuple(u % 1 for u in t)
        if t not in seen:
            seen.add(t)
            out.append(v)
    points = c.box.prod() / len(c.points) / abs(np.linalg.det(P))
    assert abs(len(out) - points) < 1e-6 * points, (len(out), points)
    return np.array(out)


def start(c, P, K, shells, smooth=1e-3, backflow=0, width=None):
    """a, u, c (, eta) over sqrt(rs), and the zero-point energies of the state and of the lattice"""
    qs = lattice_waves(c, P)
    D = dynamical(P, qs)
    exact = np.sqrt(np.clip(np.linalg.eigvalsh(D), 0, None)).sum() / 2 / len(qs)
    m = np.stack(np.meshgrid(*[np.arange(-9, 10)] * c.dim, indexing='ij'), -1).reshape(-1, c.dim)
    R = m @ P
    r = np.linalg.norm(R, axis=1)
    ok = (r > 1e-9) & (r < c.rc - 1e-9)
    R, r = R[ok], r[ok]
    f0 = lambda x: radial(x, c.rc, K)
    f1 = jax.jacfwd(lambda x: f0(x))
    f2 = jax.jacfwd(f1)
    B0, B1, B2 = (np.asarray(jax.vmap(f)(jnp.asarray(r))) for f in (f0, f1, f2))
    nn, one, cq = R[:, :, None] * R[:, None] / r[:, None, None] ** 2, np.eye(c.dim), 1 - np.cos(qs @ R.T)
    pair = -np.einsum('qr,rk,rab->kqab', cq, B2 - B1 / r[:, None], nn) - np.einsum('qr,rk,ab->kqab', cq, B1 / r[:, None], one)  # u enters log psi with a plus
    back = np.einsum('qr,rk,rab->kqab', cq, B1 * r[:, None], nn) + np.einsum('qr,rk,ab->kqab', cq, B0, one)
    phase = lambda v: tuple(u % 1 for u in np.round((v @ P.T / (2 * np.pi)) % 1, 6).tolist())
    at = {phase(q): i for i, q in enumerate(qs)}
    wave = np.zeros((shells, len(qs), c.dim, c.dim))
    for s, k2 in enumerate(c.shells[:shells]):
        for k in c.k[c.k2 == k2]:
            for v in (k, -k):
                wave[s, at[phase(v)]] -= 2 * np.outer(v, v) / 2  # w (|rho_k|^2) / n, one of each pair k, -k
    J, back, Dj = jnp.asarray(np.concatenate([pair, wave])), jnp.asarray(back), jnp.asarray(D[1:])
    d3 = np.diff(np.eye(K), 3, axis=0)

    def energy(v):
        a, t, e = jnp.exp(v[0]), v[1 : 1 + K + shells], v[1 + K + shells :]
        M = jnp.eye(c.dim) + (jnp.einsum('k,kqab->qab', e, back) if backflow else jnp.zeros((len(qs), 1, 1)))
        w = 2 * a * jnp.einsum('qca,qcb->qab', M, M) + jnp.einsum('k,kqab->qab', t, J)
        w = w[1:]
        ev = jnp.linalg.eigvalsh(w)[:, 0]
        w = w + jnp.eye(c.dim) * jnp.where(ev < 0.02, 0.02 - ev, 0.0)[:, None, None]
        E = jnp.sum(jnp.trace(w, axis1=1, axis2=2) + jnp.trace(Dj @ jnp.linalg.inv(w), axis1=1, axis2=2)) / 4 / len(qs)
        rough = smooth * (jnp.sum((d3 @ t[:K]) ** 2) + (100 * jnp.sum((d3 @ e) ** 2) if backflow else 0.0))
        return E + rough + 1e3 * jnp.sum(jnp.where(ev < 0.02, (0.02 - ev) ** 2, 0.0)), E

    vg = jax.jit(jax.value_and_grad(energy, has_aux=True))

    def fun(v):
        (f, _), g = vg(jnp.asarray(v))
        g = np.array(g)
        if width:  # given
            g[0] = 0
        return float(f), g

    v = np.zeros(1 + K + shells + (K if backflow else 0))
    v[0] = np.log(0.5 * np.sqrt(np.mean(np.linalg.eigvalsh(D)[1:])))
    if width:
        v[0] = np.log(width)
    v = minimize(fun, v, jac=True, method='BFGS', options=dict(maxiter=3000, gtol=1e-8)).x
    E = float(vg(jnp.asarray(v))[0][1])
    out = dict(a=np.exp(v[0]), u=v[1 : 1 + K], c=v[1 + K : 1 + K + shells])
    if backflow:
        out['eta'] = v[1 + K + shells :]
    return out, E, exact


def bcc():
    a = (8 * np.pi / 3) ** (1 / 3)
    return a / 2 * np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1.0]])


if __name__ == '__main__':
    for n, rs in ((27, 90), (64, 80), (216, 80)):
        c, P = Cell('bcc', n), bcc()
        K = int(np.ceil(c.rc / STEP)) + 1
        for shells in (0, 2, 4, 6):
            for smooth in (1e-4, 1e-2):
                for bf in (0, 1):
                    o, E, exact = start(c, P, K, shells, smooth, bf)
                    print(n, 'electrons, radial functions', K, 'shells', shells, 'smooth %.0e' % smooth, 'backflow', bf, 'a %.3f' % o['a'], 'Z %.5f exact %.5f above it %.2f uHa at rs %d' % (E, exact, (E - exact) / rs**1.5 * 1e6, rs), flush=True)
