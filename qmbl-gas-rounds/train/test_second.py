"""python test_second.py: the second-order terms of state.py (`P2`) against brute force: automatic second derivatives of the free determinants, written down here a second time without state.py.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""
import sys

import jax
import jax.numpy as jnp
import numpy as np

from engine import *  # finds state.py
import state

rng = np.random.default_rng(3)
for name, lattice, nup, ndn, joint in [('2D, 5 + 9', 'square', 5, 9, 0), ('3D, 7 + 7', 'sc', 7, 7, 0), ('2D, 9 alike', 'triangular', 9, 0, 0), ('3D, 4 + 3 in one determinant', 'bcc', 4, 3, 1), ('2D, 5 + 9 with lifts', 'square', 5, 9, 2)]:
    n, rs = nup + ndn, 5.0
    ins = {'lattice': lattice, 'params': {'N_up': nup, 'N_dn': ndn, 'rs': rs}}
    c = Cell(lattice, n)
    dim, counts = c.dim, (n, n) if joint == 1 else (nup, ndn) if ndn else (nup,)
    waves = [orbitals(c, m) for m in counts]
    if joint == 1:  # other waves for the down electrons, two of them in one orbital
        waves[1] = np.concatenate([waves[1], np.array([[[*c.k[i + 5], 0.3, 0.4, 2.0]] for i in range(n)])], 1)
        waves[0] = np.concatenate([waves[0], np.zeros((n, 1, dim + 3))], 1)
    most = max(map(len, waves))
    p = {'u0': np.zeros((1, 6)), 'c': np.zeros(0), 'b': np.zeros(0), 'top': np.ones((1, 2)), 'e0': np.zeros(0), 'B0': np.zeros((0, 0)), 't': np.array([0.1, 0.2, 0.3]), 'first': 1}
    p['wave'] = np.stack([np.concatenate([w, np.zeros((most - len(w), *w.shape[1:]))]) for w in waves])
    if joint == 1:
        p['joint'] = 1
    if joint == 2:
        p['cq'] = rng.standard_normal((3, 4))
    x = rng.random((n, dim)) * c.box
    up = np.arange(n) < nup
    psi = lambda P: (lambda a: a[0][0] * jnp.exp(a[1][0]))(state.build(ins)({**p, **({} if P is None else {'P2': P})}, x.reshape(1, -1) * rs))
    wave = [jnp.asarray(w) for w in p['wave']]
    mix = lambda w: w[..., dim + 1] * (jnp.exp(-w[..., -1:] / np.array([6.0, 3.0, 1.5, 0.75])) @ np.array([0.1, 0.2, 0.3, 0.4]))

    def D(y, S):  # the determinants with exp(1/2 S_i,ab d_a d_b) on every row, less the mean over the filled waves
        blocks = []
        for i in range(n):
            w = wave[0 if up[i] else -1][: n if joint == 1 else nup if up[i] else ndn]
            q = w[..., :dim]
            e = jnp.einsum('owa,ab,owb->ow', q, S[i], q)
            blocks.append((jnp.cos(q @ y[i] + w[..., dim]) * mix(w) * jnp.exp(-(e - e[:, 0].mean()) / 2)).sum(1))
        return jnp.linalg.det(jnp.stack(blocks)) if joint == 1 else jnp.linalg.det(jnp.stack(blocks[:nup])) * (jnp.linalg.det(jnp.stack(blocks[nup:])) if ndn else 1.0)

    P = 0.05 * rng.standard_normal((2, 4, 3))
    W, S = np.zeros((n, n, dim, dim)), np.zeros((n, dim, dim))
    for i in range(n):
        for j in range(n):
            R, r2 = c.nearest(x[i] - x[j], np)
            if i != j and r2 < c.rc**2:
                g = np.exp(-r2 / (2 * np.array(state.WIDTH) ** 2)) * (1 - (r2 / c.rc**2) ** 3) ** 3
                k = P[0 if up[i] == up[j] or joint == 1 else 1] @ g
                W[i, j] = k[0] * np.eye(dim) + k[1] * np.outer(R, R)
                S[i] += k[2] * np.eye(dim) + k[3] * np.outer(R, R)
    S = jnp.asarray(S)
    H = jax.hessian(D)(jnp.asarray(x), S)
    full = D(x, S) + 0.5 * sum((W[i, j] * H[i, :, j, :]).sum() for i in range(n) for j in range(n) if i != j)
    one = psi(None) / D(x, 0 * S)  # contact term
    # one electron twice: the heat equation of every row, d/dt D(t S) = 1/2 sum_i S_i,ab (d_ia d_ib + mean of q_a q_b) D(t S) at t = 1
    lhs = jax.jvp(lambda t: D(x, t * S), (1.0,), (1.0,))[1]
    low = lambda i: wave[0 if up[i] else -1][: n if joint == 1 else nup if up[i] else ndn][:, 0, :dim]
    rhs = 0.5 * sum((S[i] * (H[i, :, i, :] + D(x, S) * low(i).T @ low(i) / len(low(i)))).sum() for i in range(n))
    if joint == 2:  # the lifts see S too: every wave K that comes in has its factor; brute force over all lifts of this small cell
        t, qs = lift_table(lattice, nup, ndn)
        F = p['cq'] @ np.exp(-np.outer(np.array(LIFT_S), (qs**2).sum(1))) * 2 * len(c.points) / c.box.prod()
        sums = []
        for w, lo, hi in ((t[0], 0, nup), (t[1], nup, n)):
            k = np.concatenate([np.zeros((1, dim)), w['h'], -w['h']])
            fac = lambda q, i: np.exp(-0.5 * (q @ np.asarray(S[i]) @ q - np.mean([v @ np.asarray(S[i]) @ v for v in k])))
            M = np.array([[np.exp(1j * v @ x[i]) * fac(v, i) for v in k] for i in range(lo, hi)])
            tot = np.zeros((3, len(qs)), complex)
            for a, i, q, s, d in zip(w['a'], w['i'], w['q'], w['s'], w['d']):
                N = M.copy()
                N[:, i] = [np.exp(1j * w['K'][a] @ x[l]) * fac(w['K'][a], l) for l in range(lo, hi)]
                r = np.linalg.det(N) / np.linalg.det(M)
                tot[:, q] += np.exp(-np.array(LIFT_B) * d) * (r if s > 0 else r.conj())
            sums.append(tot)
        lx = (F * np.real(sums[0] * sums[1].conj())).sum()
        base = {k: v for k, v in p.items() if k != 'cq'}
        a = state.build(ins)(base, x.reshape(1, -1) * rs)
        one = a[0][0] * jnp.exp(a[1][0]) / D(x, 0 * S)
        full = full + lx * D(x, S)
    print(f'{name}: psi / e^U {float(psi(P) / one):.12e}, brute force {float(full):.12e}, off {abs(float(psi(P) / one / full - 1)):.1e}; heat equation of the rows off {abs(float(lhs / rhs - 1)):.1e}; '
          f'psi with P2 = 0 off {abs(float(psi(np.zeros((2, 4, 3))) / psi(None) - 1)):.1e}', flush=True)
