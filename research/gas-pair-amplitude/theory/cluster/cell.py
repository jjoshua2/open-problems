"""derive.Cell with pair amplitudes from the transcorrelated distinguishable-cluster equations: psi = exp(U) exp(T) |Fermi sea>, U chosen so that T has no part that is the same for all pairs"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from derive import KF, Cell, contact
from tcd import TCD, square
from flow import Flow


class TC(Cell):
    def __init__(s, *a, top=None, same=False, screen=0, **k): s.top = top; s.same = same; s.screen = screen; s.ring = None; super().__init__(*a, **k)

    def grid(s, u, n=64):
        k = np.fft.fftfreq(n, 1 / n).astype(int); K = np.stack(np.meshgrid(k, k, k, indexing='ij')).reshape(3, -1); k2 = (K ** 2).sum(0); out = np.zeros(n ** 3); far = (k2 > 0) & (k2 < (n // 2 - 1) ** 2)
        if s.lattice != 'sc': raise SystemExit('sc only')
        m2 = np.unique(k2[far]); out[far] = np.interp(k2[far], m2, .5 * contact(s.b * np.sqrt(m2), s.radius) * 3 / 4 / np.pi * s.rs); out = out.reshape((n,) * 3); out[tuple(s.near.T % n)] = u[s.star]; return out / s.N

    def solve(s):
        """first version of the theory: start and reference; s.nT: stars whose empty waves all lie in the basis are solved, the rest keeps the first version"""
        super().solve(); s.scale = np.ones((2, len(s.stars))); top = s.basis_top = s.top or (3.2 * KF / s.b) ** 2; far = .5 * contact(s.q, s.radius) * 3 / 4 / np.pi * s.rs
        s.nT = sum((np.sqrt(q2) + np.sqrt(s.fermi)) ** 2 <= top * (1 + 1e-9) for q2, _ in s.stars[:s.nJ]); s.ring = Cell(s.lattice, s.up, s.down, s.rs, *s.ranges); s.u = s.ring.unlike(1., True)[:, 0]; s.u[s.nJ:] = far[s.nJ:]; s.u0 = s.u.copy()

    def table(s, c, T):
        """N times the amplitudes T[i, j, a] in the layout of Cell.T"""
        at = {tuple(v): i for i, v in enumerate(s.sea)}; out = []
        for (_, G), k in zip(s.stars, s.k):
            G = np.array(G); i = np.array([at[tuple(v)] for v in k]); j = np.array([at[tuple(-v)] for v in k]); K = k + G; ok = (K ** 2).sum(1) <= s.basis_top; a = np.where(ok, c.at[tuple((K * ok[:, None]).T)], 0); a = np.where(ok, a, 0); out.append(s.N * T[i[:, None], j[None], a[:, None]] * ok[:, None])
        return out

    def carry_over(s, x, rounds=30, tol=1e-4, steps=8, log=False):
        """solves for T with the pair function x u, then moves the pair part of T into the exponent: exp(x u) exp(T) = exp(x u + g) exp(T'), T' without a part that is the same for all pairs"""
        top = s.basis_top; w = s.waves[(s.waves ** 2).sum(1) <= top * (1 + 1e-9)]; g0 = s.grid(s.u0) * x; c = s.cc = TCD(w, s.up, s.rs, s.b, top, g0, square(g0, s.b), screen=s.screen); c.solve(); f = Flow(w, s.up, s.rs, s.b, top)
        u = s.u.copy(); us, fs = [], []
        for n in range(rounds):
            T = f.set(g0 - s.grid(u)).run(c.T, steps); s.amp = s.table(c, T); r = s.unlike(1.)[:s.nT, 0]
            if log: print('round %2d  largest mean amplitude %.1e  u' % (n, abs(r).max()), np.round(u[:5], 3), flush=True)
            if abs(r).max() < tol: break
            us.append(u[:s.nT].copy()); fs.append(r.copy()); us, fs = us[-6:], fs[-6:]; X = us[-1] + fs[-1]
            if len(us) > 1: dF = np.array([fs[-1] - a for a in fs[:-1]]).T; dU = np.array([us[-1] - a for a in us[:-1]]).T; z = np.linalg.lstsq(dF, fs[-1], rcond=1e-8)[0]; X = X - (dU + dF) @ z
            u = u.copy(); u[:s.nT] = X
        s.u = u; s.T = s.amp; s.finish()

    def repel(s): pass

    def pair(s, i):
        """amplitudes that exp(U) exp(T) has in the ring approximation, both kinds of spins: U screened by itself, T created first and its ends moved on by the screened U"""
        U, T, n = 2 * s.u[i], 2 * s.T[i], s.N; W = U / (1 - U * len(s.k[i]) / n); C = W + T + W / n * (T.sum(0)[None] + T.sum(1)[:, None]) + (W / n) ** 2 * T.sum(); return C / 2, C / 2

    def finish(s, rounds=6):
        """numbers of the state: like and unlike spins have their own, the orbitals also take excitations back"""
        s.amp = s.amp_old = s.amp_like = [t + a for t, a in zip(s.T, s.u)]
        for _ in range(rounds):
            s.now = (s.unlike(1.),) * 2 if s.same else (s.like(), s.unlike(1.)); Cell.exponent(s)
            for i in range(s.nT, len(s.stars)): s.amp[i], s.amp_like[i] = s.ring.amp[i], s.ring.amp_like[i]

    def exponent(s): s.amp = [t + a for t, a in zip(s.T, s.u)]; s.amp_like = s.amp; s.amp_old = s.amp


if __name__ == '__main__':
    lattice, up, rs, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; o = [float(a) for a in sys.argv[5:]]; s = TC(lattice, up, up, rs, *o[:3], top=(o[4] or None) if len(o) > 4 else None, rounds=0, same=True); s.carry_over(o[5] if len(o) > 5 else .5, log=True)
    zero = np.zeros((64,) * 3); c = s.cc; w = np.concatenate([c.sea, c.vir]); hf = TCD(w, up, rs, s.b, (w ** 2).sum(1).max(), zero, zero).ref / rs ** 2 / s.N; print('total %.6f below plane waves' % (c.energy(c.T) - hf), '| u', np.round(s.u[:6], 3))
    extra = s.three(o[3]) if o[3] else None; s.write(out, extra)
