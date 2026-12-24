"""Alternating-direction solver for the relaxation in relax.py. It only proposes a certificate.

A certificate is one number per orbit of Gram entries (zeta), one multiplier per equality (lam) and one
nonnegative multiplier per row of D y >= 0 (tau). Entries without a moment variable are free in the
relaxation, so the certificate vanishes there.
"""
import ctypes
import os
import subprocess
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.linalg import cython_blas, cython_lapack
from relax import identity

HERE = os.path.dirname(os.path.abspath(__file__))


def library(name):
    src, out = os.path.join(HERE, name + ".cpp"), os.path.join(HERE, "build", name + ".so")
    if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        part = f"{out}.{os.getpid()}"
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", "-o", part, src], check=True)
        os.replace(part, out)
    return ctypes.CDLL(out)


def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def pointer(module, name):
    """Address of a LAPACK or BLAS routine that scipy ships."""
    capsule = module.__pyx_capi__[name]
    api = ctypes.pythonapi
    api.PyCapsule_GetName.restype, api.PyCapsule_GetName.argtypes = ctypes.c_char_p, [ctypes.py_object]
    api.PyCapsule_GetPointer.restype, api.PyCapsule_GetPointer.argtypes = ctypes.c_void_p, [ctypes.py_object, ctypes.c_char_p]
    return ctypes.c_void_p(api.PyCapsule_GetPointer(capsule, api.PyCapsule_GetName(capsule)))


class Solver:
    def __init__(self, P, rho=1.0, pay=lambda r: -np.minimum(r[1:], 0).sum()):
        """pay: cost of the left-over coefficients."""
        self.P, self.rho = P, rho
        M = (P.normal() + P.D.T @ P.D).tocsc()
        self.m0 = M[1:, 0].toarray().ravel()
        M = M[1:, 1:]
        B = P.B[:, 1:]
        self.m, self.e = M.shape[0], B.shape[0]
        self.eq_scale = 1 / np.sqrt(np.asarray(B.multiply(B).sum(axis=1)).ravel())
        self.Bs = (sp.diags(self.eq_scale) @ B).tocsr()
        size = abs(M.diagonal()).max()
        self.lu = sla.splu((M + 1e-11 * size * sp.identity(self.m, format="csc")).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0,
                           options=dict(SymmetricMode=True))
        self.MB = np.stack([self.lu.solve(row.toarray().ravel()) for row in self.Bs], axis=1)
        schur = self.Bs @ self.MB
        self.schur = np.linalg.pinv((schur + schur.T) / 2, rcond=1e-10, hermitian=True)
        self.beq = -self.eq_scale * P.B[:, 0].toarray().ravel()
        self.mult = [g.mult for g in P.grids]
        shapes = [[len(x) for x in Xb] for Xb in P.blocks_of(np.zeros(self.m + 1))]
        self.shapes = shapes
        self.size = np.array([n for Xb in shapes for n in Xb], dtype=np.int32)
        self.start = np.concatenate([[0], np.cumsum(self.size.astype(np.int64)**2)])
        self.buffer = np.empty(self.start[-1])
        self.cut = self.start[-1]              # matrices come first, then the rows of D y
        self.lib = library("positive")
        self.lapack = pointer(cython_lapack, "dsyevd"), pointer(cython_blas, "dgemm")
        one = np.eye(1, self.m + 1)[0]
        self.w = np.concatenate([self.flat(P.blocks_of(one)), P.D @ one])
        self.margin = np.zeros(self.m + 1)     # wanted left-over coefficients, see refine
        self.pay = pay

    def solve(self, rhs, eq):
        """Moments y and multipliers nu with M y + B' nu = rhs and B y = eq."""
        y = self.lu.solve(rhs)
        nu = self.schur @ (self.Bs @ y - eq)
        return y - self.MB @ nu, nu

    def flat(self, X):
        return np.concatenate([x.ravel() for b in X for x in b])

    def view(self, a):
        out, i = [], 0
        for b in self.shapes:
            out.append([a[self.start[i + k]:self.start[i + k + 1]].reshape(n, n) for k, n in enumerate(b)])
            i += len(b)
        return out

    def positive(self, w):
        w = np.ascontiguousarray(w)
        self.lib.split(len(self.size), ptr(self.size), ptr(self.start), ptr(w), ptr(self.buffer), *self.lapack)
        return np.concatenate([self.buffer, np.maximum(w[self.cut:], 0)])

    def step(self, w, relax):
        """One Douglas-Rachford step on w = S + U."""
        P = self.P
        s = self.positive(w)
        u = w - s
        d = s - u
        t = P.rows_of(self.view(d))
        y, nu = self.solve((P.from_rows(t) + P.D.T @ d[self.cut:])[1:] - self.m0 - P.c[1:] / self.rho, self.beq)
        self.y = np.concatenate([[1.0], y])
        change = [v - x / m for v, x, m in zip(P.values(self.y), t, self.mult)]
        g = np.concatenate([d[:self.cut] + self.flat([gr.blocks(x) for gr, x in zip(P.grids, change)]), P.D @ self.y])
        self.s, self.u, self.nu, self.g = s, u, nu, g
        return relax * g + (1 - relax) * s + u

    def result(self):
        """Orbit coefficients and multipliers proposed by the last step."""
        rows = self.P.rows_of(self.view(-self.rho * self.u))
        return [x / m for x, m in zip(rows, self.mult)], -self.rho * self.nu * self.eq_scale, -self.rho * self.u[self.cut:]

    def rest(self, zeta, lam, tau):
        """What is left of the energy: its first entry is the floor, negative others must be paid."""
        P = self.P
        return P.c - P.from_rows([z * m for z, m in zip(zeta, self.mult)]) - P.B.T @ lam - P.D.T @ tau

    def match(self, zeta, lam, tau):
        """Least change of the certificate that leaves exactly the margin (tau may become negative)."""
        y, nu = self.solve((self.rest(zeta, lam, tau) - self.margin)[1:], np.zeros(self.e))
        y = np.concatenate([[0.0], y])
        return [z + v for z, v in zip(zeta, self.P.values(y))], lam + nu * self.eq_scale, tau + self.P.D @ y

    def polish(self, zeta, lam, tau, steps):
        """Alternate between positive matrices and exact matching."""
        for _ in range(steps):
            w = self.positive(np.concatenate([self.flat([g.blocks(z) for g, z in zip(self.P.grids, zeta)]), tau]))
            zeta = [x / m for x, m in zip(self.P.rows_of(self.view(w)), self.mult)]
            zeta, lam, tau = self.match(zeta, lam, w[self.cut:])
        return zeta, lam, tau

    def lifted(self, zeta, lam, tau, room=1e-10):
        """Match the energy, then add a multiple of the identity to every block that is not positive."""
        for _ in range(2):
            zeta, lam, tau = self.match(zeta, lam, tau)
        zeta, tau = [z.copy() for z in zeta], np.maximum(tau, 0)
        lifts = []
        for a, b in enumerate(self.P.blocks):
            least = min(np.linalg.eigvalsh(z)[0] for z in self.P.grids[a].blocks(zeta[a]))
            lifts.append(max(room - least, 0))
            zeta[a] += lifts[-1] * identity(b)
        r = self.rest(zeta, lam, tau)
        return r[0] - self.pay(r), zeta, lam, tau, lifts

    def refine(self, zeta, lam, tau, rounds, steps):
        """Polish; then ask for a small positive rest wherever it came out negative. A negative rest costs its size,
        a positive one only shifts the floor by its size times the moment, which is much smaller."""
        best = None
        for i in range(rounds):
            zeta, lam, tau = self.polish(zeta, lam, tau, steps)
            new = self.lifted(zeta, lam, tau)
            if best is None or new[0] > best[0]:
                best = new
            self.margin[1:] += 1.5 * np.maximum(-self.rest(*new[1:4])[1:], 0)
        return best

    def change(self, rho):
        self.w = self.s + self.u * (self.rho / rho)
        self.rho = rho

    def run(self, iterations, relax=1.6, memory=15, log=print, every=100, seconds=1e9):
        P, start = self.P, time.time()
        weight = np.concatenate([np.full(n * n, t**.5) for wt, b in zip(P.weights, self.shapes) for n, t in zip(b, wt)] + [np.ones(P.D.shape[0])])
        w, dF, dG, last, rejected = self.w, [], [], None, 0
        for it in range(1, iterations + 1):
            g = self.step(w, relax)
            f = g - w
            size = np.linalg.norm(weight * f)
            if last is not None and size > 2 * last[2]:
                rejected += 1
                w, last, dF, dG = last[1], None, [], []
                continue
            if last is not None:
                dF.append(weight * (f - last[0])); dG.append(g - last[1])
                if len(dF) > memory: dF.pop(0); dG.pop(0)
            last = (f, g, size)
            w = g
            if dF:
                F = np.array(dF)
                K = F @ F.T
                w = g - np.array(dG).T @ np.linalg.solve(K + 1e-10 * np.trace(K) * np.eye(len(K)), F @ (weight * f))
            if it % every == 0 or it == iterations or time.time() - start > seconds:
                proposal = self.result()
                r = self.rest(*proposal)
                low, *_, lifts = self.lifted(*proposal)
                log(f"{it:6d} {time.time()-start:6.0f}s energy {P.c @ self.y:.6f} dual {r[0]:.6f} rest {abs(r[1:]).sum():.1e} floor {low:.6f} "
                    f"lifts {' '.join(f'{x:.0e}' for x in lifts)} step {size:.1e} rho {self.rho:.0e} rej {rejected}", flush=True)
                self.w = g
                if time.time() - start > seconds:
                    break
        return self.result()
