"""Alternating-direction solver for the relaxation in relax.py.

It only proposes a certificate: positive matrices Z_k and multipliers for the equalities. Any such
pair gives a floor, because a moment is bounded (`most`) and pays for whatever does not cancel.
"""
import ctypes
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.linalg import cython_blas, cython_lapack
from relax import library


def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def pointer(module, name):
    """Address of a LAPACK or BLAS routine that scipy ships."""
    capsule = module.__pyx_capi__[name]
    api = ctypes.pythonapi
    api.PyCapsule_GetName.restype, api.PyCapsule_GetName.argtypes = ctypes.c_char_p, [ctypes.py_object]
    api.PyCapsule_GetPointer.restype, api.PyCapsule_GetPointer.argtypes = ctypes.c_void_p, [ctypes.py_object, ctypes.c_char_p]
    return ctypes.c_void_p(api.PyCapsule_GetPointer(capsule, api.PyCapsule_GetName(capsule)))


def floor(P, V, lam):
    """Lower bound per site from the coefficients V of positive matrices and multipliers, in double precision."""
    r = P.c - sum(A.T @ (b.count * v) for A, b, v in zip(P.A, P.blocks, V)) - P.B.T @ lam
    return r[0] - (P.most[1:] * np.abs(r[1:])).sum(), r


class Solver:
    def __init__(self, P, rho=5e-3):
        self.P = P
        M = P.normal()[1:, 1:]
        B = P.B[:, 1:]
        self.m, self.e = M.shape[0], B.shape[0]
        # Scale the equalities and keep the system regular if some of them are dependent.
        size = np.sqrt(np.asarray(B.multiply(B).sum(axis=1)).ravel())
        self.eq_scale = 1 / size
        self.Bs = (sp.diags(self.eq_scale) @ B).tocsr()
        self.lu = sla.splu(M + 1e-9 * sp.identity(self.m, format="csc"), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0,
                           options=dict(SymmetricMode=True))
        self.MB = np.stack([self.lu.solve(row.toarray().ravel()) for row in self.Bs], axis=1) if self.e else np.zeros((self.m, 0))
        schur = self.Bs @ self.MB
        self.schur = np.linalg.pinv((schur + schur.T) / 2, rcond=1e-10, hermitian=True)
        self.const = P.blocks_of(np.eye(1, len(P.keys))[0])
        self.origin = [A @ np.eye(1, len(P.keys))[0] for A in P.A]
        self.whole = all(b.all for b in P.blocks)
        self.unit = None
        self.beq = -np.asarray(self.Bs @ np.zeros(self.m)) - self.eq_scale * P.B[:, 0].toarray().ravel()
        self.rho = rho
        self.size = np.array([len(x) for Xb in self.const for x in Xb], dtype=np.int32)
        self.start = np.concatenate([[0], np.cumsum(self.size.astype(np.int64)**2)])
        self.buffer = np.empty(self.start[-1])
        self.ones = np.concatenate([np.eye(n).ravel() for n in self.size])
        self.lib = library("positive")
        self.lapack = {"double": (pointer(cython_lapack, "dsyevd"), pointer(cython_blas, "dgemm")),
                       "single": (pointer(cython_lapack, "ssyevd"), pointer(cython_blas, "sgemm"))}

    def solve(self, rhs, eq):
        """Moments y and multipliers nu with M y + B' nu = rhs and B y = eq."""
        y = self.lu.solve(rhs)
        nu = self.schur @ (self.Bs @ y - eq)
        return y - self.MB @ nu, nu

    def split(self, w, precision="double"):
        """Positive parts of the matrices in w, left in the buffer."""
        getattr(self.lib, "split_" + precision)(len(self.size), ptr(self.size), ptr(self.start), ptr(w), ptr(self.buffer), *self.lapack[precision])

    def positive(self, V, margin=0.0):
        """Coefficients of the momentum blocks after their eigenvalues have been raised to `margin`."""
        w = self.flat(self.P.blocks_from(V)) - margin * self.ones
        self.split(w)
        return [e / b.count for b, e in zip(self.P.blocks, self.P.entries_of(self.view(self.buffer + margin * self.ones)))]

    def least(self, V):
        """Lowest eigenvalue of each block over all momenta."""
        return [min(np.linalg.eigvalsh(z)[0] for z in Zb) for Zb in self.P.blocks_from(V)]

    def repair(self, V, lam):
        """Match the energy, lift every block to positive by a multiple of the identity, and state the floor."""
        V, lam = self.match(V, lam)
        V = [v.copy() for v in V]
        for b, v, low in zip(self.P.blocks, V, self.least(V)):
            if low < 0:
                v[b.diagonal] -= low
                if b.unit is not None:
                    v[b.row[b.unit]] -= low / b.size
        return floor(self.P, V, lam)[0], V, lam

    def polish(self, V, lam, steps, margin=0.0, value=None, memory=15):
        """Alternate between exactly matching the energy and matrices >= margin, with Anderson acceleration.

        value: floor that the certificate has to keep; a little below the optimum there is room inside the cone."""
        weight = np.sqrt(np.concatenate([b.count for b in self.P.blocks]))
        cut = np.cumsum([len(v) for v in V])
        V, lam = self.match(V, lam, value)
        dF, dG, last = [], [], None
        for _ in range(steps):
            at = np.concatenate(V)
            V, lam = self.match(self.positive(V, margin), lam, value)
            g = np.concatenate([*V, lam])
            f = weight * (g[:len(at)] - at)
            size = np.linalg.norm(f)
            if size < 1e-12:                        # already inside the cone; further steps would only extrapolate noise
                break
            if last is not None:
                if size > 1.5 * last[2]:            # extrapolated too far: forget the past
                    dF, dG = [], []
                dF, dG = (dF + [f - last[0]])[-memory:], (dG + [g - last[1]])[-memory:]
            last = f, g, size
            if dF:
                F = np.array(dF)
                A = F @ F.T
                g = g - np.array(dG).T @ np.linalg.solve(A + 1e-12 * np.trace(A) * np.eye(len(A)), F @ f)
            *V, lam = np.split(g, cut)
        return V, lam

    def match(self, V, lam, value=None):
        """Smallest change of the coefficients that reproduces the energy (and the wanted value)."""
        P = self.P
        r = floor(P, V, lam)[1]
        y, nu = self.solve(r[1:], np.zeros(self.e))
        y = np.concatenate([[0.0], y])
        if value is not None:                               # one more equation: the coefficient of the constant
            if self.unit is None:
                row = np.asarray(P.normal()[0].todense()).ravel()
                z, mu = self.solve(-row[1:], np.zeros(self.e))
                self.unit = row, np.concatenate([[1.0], z]), mu
            row, up, mu = self.unit
            miss = (r[0] - value - row @ y) / (row @ up)
            y, nu = y + miss * up, nu + miss * mu
        return [v + A @ y for v, A in zip(V, P.A)], lam + nu * self.eq_scale

    def step(self, w, relax):
        """One Douglas-Rachford step on w = S + U."""
        P = self.P
        view = self.view
        self.split(w, "single")
        s = self.buffer.copy()
        u = w - s
        x = view(s - u)
        e = P.entries_of(x)
        rhs = sum(A.T @ (a - b.count * c) for A, a, b, c in zip(P.A, e, P.blocks, self.origin))
        y, nu = self.solve(rhs[1:] - P.c[1:] / self.rho, self.beq)
        self.y = np.concatenate([[1.0], y])
        if self.whole:
            g = self.flat(P.blocks_of(self.y))
        else:                                       # free entries stay as they are
            g = s - u + self.flat(P.blocks_from([A @ self.y - a / b.count for A, a, b in zip(P.A, e, P.blocks)]))
        self.s, self.u, self.nu, self.g = s, u, nu, g
        return relax * g + (1 - relax) * s + u

    def flat(self, X):
        return np.concatenate([x.ravel() for b in X for x in b])

    def view(self, a):
        out, i = [], 0
        for b in self.const:
            out.append([a[self.start[i + k]:self.start[i + k + 1]].reshape(x.shape) for k, x in enumerate(b)])
            i += len(b)
        return out

    def result(self):
        """Coefficients of the positive matrices, and multipliers, proposed by the last step."""
        Z = self.view(-self.rho * self.u)
        return [e / b.count for b, e in zip(self.P.blocks, self.P.entries_of(Z))], -self.rho * self.nu * self.eq_scale

    def change(self, rho):
        """New penalty; the proposed certificate -rho U stays the same."""
        self.w = self.s + self.u * (self.rho / rho)
        self.rho = rho

    def run(self, iterations, relax=1.5, memory=12, log=print, every=100, seconds=1e9, w=None):
        P = self.P
        start = time.time()
        self.flat_const = self.flat(self.const)
        weight = np.concatenate([np.full(x.size, t**.5) for wt, b in zip(P.weights, self.const) for x, t in zip(b, wt)])
        self.w = w = self.flat_const.copy() if w is None else w
        F, G, gram = np.empty((memory, len(w))), np.empty((memory, len(w))), np.zeros((memory, memory))
        last, used, rejected = None, 0, 0           # columns of F, G: changes of the residual and of the step
        for it in range(1, iterations + 1):
            g = self.step(w, relax)
            f = weight * (g - w)
            size = np.linalg.norm(f)
            if last is not None and size > 2 * last[2]:      # the extrapolation went wrong: go back to the plain step
                rejected += 1
                w, last, used = last[1], None, 0
                continue
            if last is not None:
                j = used % memory
                F[j], G[j] = f - last[0], g - last[1]
                used += 1
            last = (f, g, size)
            if used:
                m = min(used, memory)
                both = F[:m] @ np.stack([F[j], f], axis=1)
                gram[j, :m] = gram[:m, j] = both[:, 0]
                A = gram[:m, :m]
                w = g - np.linalg.solve(A + 1e-10 * np.trace(A) * np.eye(m), both[:, 1]) @ G[:m]
            else:
                w = g
            if it % every == 0 or it == iterations or time.time() - start > seconds:
                r = floor(P, *self.result())[1]
                rp = np.linalg.norm(weight * (self.g - self.s)) / np.linalg.norm(weight * self.s)
                rd = np.linalg.norm(r[1:]) / np.linalg.norm(P.c)
                log(f"{it:6d} {time.time()-start:7.0f}s energy {P.c @ self.y:.7f} dual {r[0]:.7f} "
                    f"step {size:.2e} primal {rp:.1e} dual {rd:.1e} rho {self.rho:.1e} rejected {rejected}", flush=True)
                self.w = g
                if time.time() - start > seconds:
                    break
