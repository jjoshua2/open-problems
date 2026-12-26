"""Pair amplitudes in the presence of the state's own exponent: psi = exp(U) exp(T) |Fermi sea>, U = sum over pairs of u(r), T from the distinguishable-cluster equations of exp(-U) H exp(U).
Two electrons k -> K, l -> L (q = K - k) have the matrix element  V0(q) + X(k -> K) + X(l -> L)  with
  V0 = v(q) + w(q) - N q^2 u(q)^2,  w: Fourier transform of -|grad u|^2
  X(k -> K) = u(K - k) [ (K^2 - k^2) / 2 + (K - k) . (F(K) - F(k)) ] - C(k -> K),  F(x) = sum_p (x - p) u(x - p),  C(k -> K) = sum_p (p - k) . (K - p) u(p - k) u(K - p),  p in the Fermi sea.
The terms with F, C and N come from three-electron operators with one electron averaged over the sea; what is left of them is dropped.
Units of dcd.py."""
import numpy as np
from dcd import DCD


def square(u, b):
    """Fourier transform of -|grad u|^2 on the grid of u"""
    n = len(u); k = np.fft.fftfreq(n, 1 / n); K = np.meshgrid(k, k, k, indexing='ij'); g = [np.fft.ifftn(1j * b * a * u).real * n ** 3 for a in K]; return -np.fft.fftn(sum(x * x for x in g)).real / n ** 3


class TCD(DCD):
    def __init__(s, waves, up, rs, b, top, u, w, three=1., log=None, screen=0):
        """u, w: periodic grids over the integer vector n of the transfer"""
        super().__init__(waves, up, rs, b, top, log); P = np.concatenate([s.sea, s.vir]); n2 = (P ** 2).sum(1); d2 = np.maximum(n2[:, None] + n2[None] - 2 * P @ P.T, 0); o = up; N = s.N; s.o = o
        n = len(u); at = tuple((P[None, :, a] - P[:, None, a]) % n for a in range(3)); uu = u[at]; q2 = b * b * d2; V0 = np.where(d2 > 0, s.c / np.maximum(d2, 1), 0.) + np.where(d2 > 0, w[at], 0.); del at; V1 = -three * N * q2 * uu ** 2                                     # V0[k, K] is a function of K - k only
        A = [b * (P[None, :o, a] - P[:, None, a]) * uu[:, :o] for a in range(3)]                                                       # (p - x) u(p - x): x, p
        C = -sum(a @ a.T for a in A); F = -np.stack([a.sum(1) for a in A], 1); PF = b * P @ F.T                                          # K . F(k)
        proj = np.diag(PF)[None] + np.diag(PF)[:, None] - PF - PF.T                                                                  # (K - k) . (F(K) - F(k)), symmetric
        kin = b * b * (n2[None] - n2[:, None]) / 2; s.X = X = uu * (kin + three * proj) - three * C; s.V0 = V0 + V1; g = -np.diag(C)     # X[k, K]
        ex = (V0[:, :o]).sum(1); s.e = b * b * n2 / 2 - ex + three * .5 * (N * g + 2 * g[:o].sum()) - .5 * (V1[:, :o] + (uu * three * proj - three * C)[:, :o] * 2).sum(1)
        s.screen = screen; s.Vx = s.V0
        if screen:
            chi = np.zeros((n,) * 3); full = s.V0[:o, :]                                                                                # screened with the static response of the free electrons in the cell
            q = np.unique(P - 0, axis=0); inside = {tuple(v) for v in s.sea}; sea = s.sea
            Q, inv = np.unique(np.sort(np.abs((P[None] - P[:, None]).reshape(-1, 3)), 1), axis=0, return_inverse=True); res = np.zeros(len(Q))
            for m, G in enumerate(Q):
                if not G.any(): continue
                kk = sea + G; free = (kk ** 2).sum(1) > (sea ** 2).sum(1).max(); res[m] = 8 * (1 / (b * b * (2 * sea[free] @ G + G @ G))).sum() if free.any() else 0.
            r = res[inv].reshape(len(P), len(P)); r = np.maximum(r, 0.); s.Vx = np.where(s.V0 > 0, s.V0 / (1 + s.V0 * r), s.V0); s.e = s.e - (s.Vx - s.V0)[:, :o].sum(1)
        two = N * (N - 1) / 2 * w[0, 0, 0] - V0[:o, :o].sum(); x3 = V1[:o, :o] + 2 * (uu * three * proj - three * C)[:o, :o]; g3 = three * (g[:o, None] + g[None, :o]); s.ref = (b * b * n2[:o]).sum() + two + (2 * g3 - x3).sum() / 3
        s.D = s.ok * (s.e[o:][None, None] + np.append(s.e[o:], 0.)[s.B] - s.e[:o][:, None, None] - s.e[:o][None, :, None]) + ~s.ok * 1.

    def rest(s, T, half=.5):
        o, m, up = s.o, len(s.vir), s.up; V, X = s.V0, s.X; Vov, Xov, Xvo = V[:o, o:], X[:o, o:], X[o:, :o]; Xoo, Voo = X[:o, :o], V[:o, :o]; pad = lambda x: np.concatenate([x, np.zeros((1,) + x.shape[1:])]); Xvo_ = pad(Xvo)
        Tt = 2 * T - s.bar(T); Bk = s.B                                                                                                      # T[i, k, a]: the partner goes to c = B[i, k, a]
        back = Xvo_[Bk, np.arange(o)[None, :, None]]                                                                                       # X(c -> k) for T[i, k, a]
        R = np.concatenate([Tt.sum(1), np.zeros((o, 1))], 1); R1 = np.concatenate([(Tt * back).sum(1), np.zeros((o, 1))], 1); Xo = np.concatenate([Xov, np.zeros((o, 1))], 1); Vo = Vov[:, None]
        Ri, Rj, R1i, R1j, Xi, Xj = R[:, None, :m], R[s.J, s.B], R1[:, None, :m], R1[s.J, s.B], Xo[:, None, :m], Xo[s.J, s.B]
        out = Vo + Xi + Xj + Ri * (Vo + Xj) + R1i + Rj * (Vo + Xi) + R1j + Ri * Rj * Vo + R1i * Rj + Ri * R1j                                    # driver, rings
        Z = (T.reshape(-1, m) @ (V[o:, o:] / 2 + X[o:, o:])).reshape(o, o, m)                                                                 # particle ladder: c -> a, the other line by exchange
        P = np.concatenate([T, np.zeros((o, 1, m))], 1); half_oo = Voo / 2 + Xoo
        for i in range(o):
            for k in range(o): Z[i] += half_oo[i, k] * P[k, s.jp[i, :, k]]                                                                   # hole ladder: i -> k
        # particle-hole ladders: - T[i, k, a] [V0(k - j) + X(j -> k) + X(c -> b)] and - T[k, j, a] [V0(k - i) + X(i -> k) + X(c -> b)]
        VX = Voo + Xoo; Vs = s.Vx[:o, :o] + Xoo; Z -= np.einsum('jk,ika->ija', Vs, T, optimize=True) + np.einsum('ik,kja->ija', Vs if s.screen > 1 else VX, T, optimize=True); Xv = np.zeros((m + 1, m + 1)); Xv[:m, :m] = X[o:, o:]
        for k in range(o): Z -= T[:, k][:, None] * Xv[s.B[:, k][:, None], s.B] + T[k][None] * Xv[s.B[k][None], s.B]
        out += Z + s.swap(Z)
        x = np.append((Tt * (Vov.T[:, :].T[:, None] + Xvo.T[:, None] + back)).sum((0, 1)), 0.); y = (Tt * (Vov[:, None] + Xvo.T[:, None] + back)).sum((1, 2)); out -= half * T * (x[None, None, :m] + x[s.B] + y[:, None, None] + y[None, :, None]); return out * s.ok

    def solve(s, **k): s.Vov_bare = s.Vov; return super().solve(**k)

    def energy(s, T):
        """total energy per electron, Ha, without the Madelung constant"""
        o = s.o; Tt = 2 * T - s.bar(T); back = np.concatenate([s.X[o:, :o], np.zeros((1, o))])[s.B, np.arange(o)[None, :, None]]; return (s.ref + (Tt * (s.V0[:o, o:][:, None] + s.X[o:, :o].T[:, None] + back)).sum()) / s.rs ** 2 / s.N
