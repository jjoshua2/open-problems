"""Tree-level state from classical motion in imaginary time.
Phi solves  sum_i eps(-i grad_i) Phi = -V + 1/2 sum_i (grad_i Phi)^2 .  With energies that add up over the bonds, A(G) per bond, its solution is the action of
electrons that move in the potential V(x, tau) = 1/N sum_{i<j} sum_G v(G) cos(G.x_ij) exp(-A(G) tau), v = -A F0, end at the given positions at tau = 0 and come from rest:
   x(tau) = r - int min(tau, s) grad V(x(s), s) ds,   U = - int (V + 1/2 x'^2) dtau,   backflow coordinate X = x(infinity).
order by order: lam V in place of V."""
import numpy as np, jax, jax.numpy as jnp


def make(P, F0, A, stars, nu, nd, nodes=14, iters=8, scale=5.):
    N = nu + nd; R = P.near[P.star < stars]; st = P.star[P.star < stars]
    half = [k for k, v in enumerate(R) if tuple(v) > (0, 0, 0)]; R, st = R[half], st[half]            # one of each pair of waves
    G = jnp.asarray(P.b * R); v = jnp.asarray(np.array([[-A[t][s] * F0[t][s] for s in st] for t in (0, 1)])) * 2 / N; a = jnp.asarray(np.array([[A[t][s] for s in st] for t in (0, 1)]))
    y, w = np.polynomial.legendre.leggauss(nodes); y, w = (y + 1) / 2, w / 2; tau = jnp.asarray(-np.log(1 - y) / scale); w = jnp.asarray(w / (scale * (1 - y)))
    low = jnp.minimum(tau[:, None], tau[None]) * w[None]; decay = jnp.exp(-a[:, None, :] * tau[None, :, None])                              # type, time, wave
    spin = np.r_[np.zeros(nu, int), np.ones(nd, int)]; up = jnp.asarray(spin == 0, float); mine = jnp.stack([up, 1 - up])
    def pieces(x, lam):                                                                          # x: time, electron, axis -> V(tau), grad V(tau)
        ph = jnp.einsum('tia,ga->tig', x, G); c, s = jnp.cos(ph), jnp.sin(ph); rc, rs_ = jnp.einsum('si,tig->stg', mine, c), jnp.einsum('si,tig->stg', mine, s)
        vv = lam * v[:, None, :] * decay                                                         # type, time, wave
        same_c, same_s = rc[spin].transpose(1, 0, 2) - c, rs_[spin].transpose(1, 0, 2) - s; oth_c, oth_s = rc[1 - spin].transpose(1, 0, 2), rs_[1 - spin].transpose(1, 0, 2)
        C = vv[0][:, None] * same_c + vv[1][:, None] * oth_c; S = vv[0][:, None] * same_s + vv[1][:, None] * oth_s        # field of the others at electron i
        pot = .5 * (c * C + s * S).sum((1, 2)); grad = jnp.einsum('tig,ga->tia', -s * C + c * S, G); return pot, grad
    def flow(r, lam):
        x = jnp.broadcast_to(r, (nodes,) + r.shape)
        for _ in range(iters): _, g = pieces(x, lam); x = r - jnp.einsum('ts,sia->tia', low, g)
        pot, g = pieces(x, lam); X = r - jnp.einsum('s,sia->ia', w * tau, g)
        speed2 = jnp.einsum('sia,sia,s->', x - r, g, w)                                           # int x'^2 = - int (x - r) x'' , x'' = grad V
        return -(w * pot).sum() + .5 * speed2, X
    def orders(r):                                                                               # everything, first order (pairs), second order (three electrons)
        f = lambda l: flow(r, l); d1 = lambda l: jax.jvp(f, (l,), (1.,))[1]; return f(1.), d1(0.), jax.tree.map(lambda t: t / 2, jax.jvp(d1, (0.,), (1.,))[1])
    return orders
