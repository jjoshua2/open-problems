"""python parquet.py DIM RS UP DN: the best pair function of a liquid from theory alone, no sampling and no fitted number.
The energy of exp(sum u(r_ij)) times free electrons is minimal, in the hypernetted-chain sums without elementary diagrams (the simplest set of the Fermi version), when
  S(k) = S0(k) / sqrt(1 + 4 S0(k)^2 V(k) / k^2)
  V(r) = (1 + G) v + |grad sqrt(1 + G)|^2 + G w,   G(k) = (S - S0) / S0^2,   w(k) = -k^2 / 2 (1/S0 - 1/S)^2 (S/S0 + 1/2)
  2 u(r) = log(1 + G(r)) - G(r) + X(r),   X(k) = 1/S0 - 1/S
with the structure factor S0 of free electrons and v = rs / r; lengths in rs, energies in 1/rs^2 Hartree, f(k) = density times the integral of f(r) exp(i k r). V = v is the random-phase approximation;
at short distance the equations become the Schroedinger equation of two electrons.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""
import sys

import numpy as np
from scipy.special import j0


class Liquid:
    def __init__(self, dim, rs, up, dn, far=16.0, points=1600, steps=2000, tol=1e-9, mix=0.1, talk=False):
        self.dim, self.rs, n = dim, rs, up + dn
        h, dk = far / points, np.pi / far
        self.r, self.k = r, k = (np.arange(points) + 0.5) * h, (np.arange(points) + 0.5) * dk
        x = np.outer(k, r)
        if dim == 3:
            kernel, self.jac, back = np.sinc(x / np.pi), 3 * r**2 * h, 2 / (3 * np.pi) * k**2 * dk
            self.v = 3 * rs / k**2
        else:
            kernel, self.jac, back = j0(x), 2 * r * h, k * dk / 2
            self.v = 2 * rs / k
        self.to_k, self.to_r = lambda f: kernel @ (f * self.jac), lambda f: kernel.T @ (f * back)
        self.S0 = S0 = sum(m / n * self.free(k / self.fermi(m / n)) for m in (up, dn) if m)
        path = [rs] if rs <= 1 else list(np.geomspace(1, rs, int(np.ceil(8 * np.log(rs))) + 1))
        S = 1 / np.sqrt(1 / S0**2 + 4 * self.v * path[0] / rs / k**2)
        for at in path:  # from the dense gas on, step by step; at every density iterated until nothing changes
            v = self.v * at / rs
            for i in range(steps):
                G = self.to_r((S - S0) / S0**2)
                w = self.to_r(-(k**2) / 4 * (1 / S**2 - 1 / S0**2 + 2 * (S - S0) / S0**2))
                s = self.near(at / r + w, G)
                G = s * s - 1
                V = v + self.to_k(G * at / r + np.gradient(s, r, edge_order=2) ** 2 + G * w)
                new = 1 / np.sqrt(np.maximum(1 / S0**2 + 4 * V / k**2, 0.05 / S0**2))
                off = np.abs(new - S).max()
                S = S + mix * (new - S)
                if off < (tol if at == rs else 1e-4):
                    break
            if talk:
                print('rs %.3f steps %d left %.1e lowest 1 + G %.4f largest S %.3f' % (at, i, off, 1 + G.min(), S.max()))
        self.S, self.G, self.off, self.steps = S, G, off, i
        last = int(2 / (r[1] - r[0]))  # equal spins: their own equation at short distance
        self.extra = np.zeros(points)
        self.extra[: last + 1] = np.log(self.pair(rs / r + w, last, dim + 1) / self.pair(rs / r + w, last, dim - 1))
        self.extra[: last + 1] -= self.extra[last]
        self.X = 1 / S0 - 1 / S
        self.T = (self.X + self.to_k(np.log(1 + G) - G)) / 2  # of u(r)
        self.rpa = (1 / S0 - np.sqrt(1 / S0**2 + 4 * self.v / k**2)) / 2

    def near(self, U, G, inner=0.9, outer=1.5):
        """sqrt(1 + G): at short distance, where 1 + G is far smaller than its error, from the equation of two electrons in the potential U"""
        r, last = self.r, int(outer / self.r[0] / 2) + 1
        f = self.pair(U, last, self.dim - 1)
        s = np.sqrt(np.maximum(1 + G, 1e-3))
        m = (r[: last + 1] > inner) & (r[: last + 1] < outer)
        f *= (s[: last + 1][m] / f[m]).mean()
        t = np.clip((r[: last + 1] - inner) / (outer - inner), 0, 1)
        t = t * t * (3 - 2 * t)
        s[: last + 1] = t * s[: last + 1] + (1 - t) * f
        return s

    def pair(self, U, last, a):
        """f of f'' + a f' / r = U f from the origin on; a = 2 in three and 1 in two dimensions, 2 more for the relative motion of equal spins (r f)"""
        r, h, f, flux = self.r, self.r[1] - self.r[0], np.ones(last + 1), 0.0
        for i in range(last):
            flux += r[i] ** a * U[i] * f[i] * h
            f[i + 1] = f[i] + h * flux / (r[i] + h / 2) ** a
        return f

    def fermi(self, part):
        return (9 * np.pi / 2 * part) ** (1 / 3) if self.dim == 3 else 2 * part**0.5

    def free(self, q):
        x = np.minimum(q / 2, 1)
        return 1.5 * x - 0.5 * x**3 if self.dim == 3 else 2 / np.pi * (np.arcsin(x) + x * np.sqrt(1 - x * x))

    def u(self, r, like=False):
        """log of the pair function at distances r, for electrons of opposite or of equal spin"""
        short = np.interp(r, self.r, (np.log(1 + self.G) - self.G) / 2 + like * self.extra)
        q = self.k
        x = np.outer(r, q)
        dk = q[1] - q[0]
        return short + (np.sinc(x / np.pi) @ (self.X / 2 * 2 / (3 * np.pi) * q**2) if self.dim == 3 else j0(x) @ (self.X / 2 * q / 2)) * dk


if __name__ == '__main__':
    dim, rs, up, dn = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    L = Liquid(dim, rs, up, dn, talk=True)
    print('steps', L.steps, 'left', L.off, 'lowest 1 + G', (1 + L.G).min())
    for q in (0.3, 0.6, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8, 10):
        i = np.argmin(abs(L.k - q))
        print('k %5.2f  S0 %.4f  S %.4f  T %.4f  random phase %.4f' % (L.k[i], L.S0[i], L.S[i], L.T[i], L.rpa[i]))
    r = np.array([0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0])
    a = L.u(r)
    print('slope at contact', (L.u(np.array([0.06])) - L.u(np.array([0.03])))[0] / 0.03, 'should be', rs / 2 if dim == 3 else rs)
    for x, y, z in zip(r, a - a[-1], L.u(r, True) - a[-1]):
        print('r %.2f  u %.3f  equal spins %.3f  1 + G %.4f' % (x, y, z, np.interp(x, L.r, 1 + L.G)))
