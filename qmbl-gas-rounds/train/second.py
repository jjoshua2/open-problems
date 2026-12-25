"""python second.py STATE.npz OUT.npz [--phi A,B,C[;A,B,C]] [--size X] [--opposite X] [--far X] [--zero]: puts the second-order terms (`P2` of state.py) into a trained state.
Start numbers: W_ij = 2 dd Phi(R_ij), S_i = -sum_j W_ij, Phi = sum_l phi_l exp(-r^2 / 2 WIDTH[l]^2), one Phi for each kind of pair. phi from --phi (equal spins; opposite spins), or from `rule`:
law 2 of notes/flow.md for S, in the random-phase approximation, without its long waves, times max(1, rs / 5), at most 4. That form was read off two fitted sets (57 electrons with spins alike in two dimensions,
rs 5 and 20); three dimensions and opposite spins are a guess. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""
import argparse

from train import *
from state import WIDTH

SIGMA = np.array(WIDTH)


def rule(dim, rs, up, dn):
    """phi of the three functions: Phi(q) = c |T| / (q^4 (1 / S0 + |T|)^2) / (1 + (0.8 / q)^4), T = N u_q and S0 = structure factor of free electrons, fitted for 0.4 < q < 5"""
    q, n = np.arange(0.4, 5.0, 0.05), up + dn
    kf = lambda part: (9 * np.pi / 2 * part) ** (1 / 3) if dim == 3 else 2 * part**0.5
    x = [(m / n, np.minimum(q / 2 / kf(m / n), 1)) for m in (up, dn) if m]
    S0 = sum(w * (1.5 * y - 0.5 * y**3 if dim == 3 else 2 / np.pi * (np.arcsin(y) + y * np.sqrt(1 - y * y))) for w, y in x)
    T = (np.sqrt(1 / S0**2 + 4 * (3 * rs / q**2 if dim == 3 else 2 * rs / q) / q**2) - 1 / S0) / 2
    phi = np.clip(rs / 5, 1, 4) * T / (q**4 * (1 / S0 + T) ** 2) / (1 + (0.8 / q) ** 4)
    H = ((2 * np.pi) ** 1.5 * SIGMA**3 / (4 * np.pi / 3) if dim == 3 else 2 * SIGMA**2) * np.exp(-(q[:, None] ** 2) * SIGMA**2 / 2)
    A = H.T @ (H * q[:, None])
    return np.linalg.solve(A + 1e-3 * np.diag(np.diag(A)), H.T @ (phi * q))


def numbers(like, opposite):
    """P2 of the functions Phi of the two kinds of pairs"""
    f = np.array([like, opposite], float)
    W = np.stack([-2 * f / SIGMA**2, 2 * f / SIGMA**4], 1)
    return np.concatenate([W, -W], 1)


def one_function(P):
    """how well S = -sum W holds: for each kind of pair the two functions of W and of S on 0 < r < 4 with weight r: size of W, size of S, size of W + S (S with its sign), all as rms of the trace and of the part along R"""
    r = np.arange(0.05, 4, 0.05)
    g = np.exp(-(r[:, None] ** 2) / (2 * SIGMA**2))
    out = []
    for k in P:
        w, s = (np.stack([g @ a, g @ a + r**2 * (g @ b)], 1) for a, b in (k[:2], k[2:]))  # across R and along R
        rms = lambda v: float(np.sqrt((v**2 * r[:, None]).sum() / (2 * r.sum())))
        out.append((rms(w), rms(s), rms(w + s)))
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('out')
    ap.add_argument('--phi', default='', help='three numbers for equal spins, then after a semicolon three for opposite spins')
    ap.add_argument('--size', type=float, default=1.0, help='factor for all start numbers')
    ap.add_argument('--opposite', type=float, default=-1.0, help='factor for opposite spins; 1, or 0 if the state has lifts, which hold most of that part')
    ap.add_argument('--far', type=float, default=0.0, help='end of the functions, half the shortest period when 0')
    ap.add_argument('--zero', action='store_true', help='start with zeros')
    a = ap.parse_args()
    s, inst, p = load(a.state)
    p, q = complete(p), inst['params']
    up, dn, rs = int(q['N_up']), int(q['N_dn']), float(q['rs'])
    dim = p['wave'].shape[-1] - 3
    f = rule(dim, rs, up, dn)
    phi = [f, f * (a.opposite if a.opposite >= 0 else 0.0 if p['cq'].size else 1.0) * (dn > 0)]
    if a.phi:
        v = [[float(y) for y in b.split(',')] for b in a.phi.split(';')]
        phi = [v[0], v[1] if len(v) > 1 else phi[1]]
    new = {**p, 'P2': numbers(*phi) * a.size * (not a.zero)} | ({'far': a.far} if a.far else {})
    x = s['x']
    E0, E1 = Engine(inst, p), Engine(inst, new)
    e0, e1 = E0.energy(p, x)[0], E1.energy(new, x)[0]
    la = [E.run(b, x, 0)[0] for E, b in ((E0, p), (E1, new))]
    d = la[1] - la[0]
    w = np.exp(2 * (d - np.median(d)))
    np.savez(a.out, **{**{k: v for k, v in s.items() if not k.startswith('p_')}, **{'p_' + k: np.asarray(v) for k, v in new.items()}})
    print('phi', np.round(phi, 4).tolist(), '; %d numbers, %d before; log|psi| changes by %.3f (rms); median local energy %.1f -> %.1f uHa per electron on the old walkers' % (
        E1.size, E0.size, d.std(), np.median(e0) / E0.n * 1e6, np.median(e1) / E0.n * 1e6))
