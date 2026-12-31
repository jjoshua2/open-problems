"""Doubles amplitudes of exp(G) exp(T) |Fermi sea> for a pair function G: dT/dx = <double | G exp(T) | sea>, connected, distinguishable-cluster form (triples dropped)"""
import numpy as np
from dcd import DCD


class Flow(DCD):
    def __init__(s, waves, up, rs, b, top): super().__init__(waves, up, rs, b, top); P = np.concatenate([s.sea, s.vir]); s.P = P

    def set(s, g):
        """g: pair function on the periodic grid of transfers"""
        n = len(g); P = s.P; o = s.up; G = g[tuple((P[None, :, a] - P[:, None, a]) % n for a in range(3))].copy(); np.fill_diagonal(G, 0.); s.Voo, s.Vov, s.Vvv = G[:o, :o], G[:o, o:], G[o:, o:]; f = -G[:, :o].sum(1); e = np.append(f[o:], 0.)
        s.F = s.ok * (f[o:][None, None] + e[s.B] - f[:o][:, None, None] - f[:o][None, :, None]); return s

    def rate(s, T): return s.F * T + s.rest(T)

    def run(s, T, steps=20):
        h = 1. / steps
        for _ in range(steps): a = s.rate(T); b = s.rate(T + h / 2 * a); c = s.rate(T + h / 2 * b); d = s.rate(T + h * c); T = T + h / 6 * (a + 2 * b + 2 * c + d)
        return T


