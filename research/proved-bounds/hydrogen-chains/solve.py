"""Alternating-direction solver (Douglas-Rachford with Anderson acceleration), as in ../squares/solve.py. It only proposes the
positive matrices; proof.py turns any such matrices into a floor."""
import ctypes
import os
import subprocess
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.linalg import cython_blas, cython_lapack

HERE = os.path.dirname(os.path.abspath(__file__))


def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def pointer(module, name):
    """Address of a LAPACK or BLAS routine that scipy ships."""
    capsule = module.__pyx_capi__[name]
    api = ctypes.pythonapi
    api.PyCapsule_GetName.restype, api.PyCapsule_GetName.argtypes = ctypes.c_char_p, [ctypes.py_object]
    api.PyCapsule_GetPointer.restype, api.PyCapsule_GetPointer.argtypes = ctypes.c_void_p, [ctypes.py_object, ctypes.c_char_p]
    return ctypes.c_void_p(api.PyCapsule_GetPointer(capsule, api.PyCapsule_GetName(capsule)))


def library():
    os.makedirs(os.path.join(HERE, "build"), exist_ok=True)
    so, src = os.path.join(HERE, "build", "positive.so"), os.path.join(HERE, "positive.cpp")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        subprocess.run(["g++", "-O3", "-march=native", "-fPIC", "-shared", "-o", so, src], check=True)
    return ctypes.CDLL(so)


class Solver:
    def __init__(self, P, rho):
        self.P, self.rho = P, rho
        self.A, self.At = P.A[:, 1:].tocsr(), P.A[:, 1:].T.tocsr()
        self.const = np.asarray(P.A[:, 0].todense()).ravel()
        M = (self.At @ self.A).tocsc()
        B = P.B[:, 1:]
        size = np.sqrt(np.asarray(B.multiply(B).sum(axis=1)).ravel())
        self.eq_scale = 1 / size
        self.Bs = (sp.diags(self.eq_scale) @ B).tocsr()
        self.m, self.e = M.shape[0], B.shape[0]
        self.lu = sla.splu(M + 1e-9 * sp.identity(self.m, format="csc"), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0, options=dict(SymmetricMode=True))
        self.MB = self.lu.solve(self.Bs.toarray().T.copy(order="F"))
        schur = self.Bs @ self.MB
        self.schur = np.linalg.pinv((schur + schur.T) / 2, rcond=1e-10, hermitian=True)
        self.beq = -self.eq_scale * P.B[:, 0].toarray().ravel()
        self.size = np.array(P.size, dtype=np.int32)
        self.start = np.concatenate([[0], np.cumsum(self.size.astype(np.int64)**2)])
        self.buffer = np.empty(self.start[-1])
        self.lib = library()
        self.lapack = pointer(cython_lapack, "dsyevd"), pointer(cython_blas, "dgemm")

    def solve(self, rhs, eq):
        """Moments y and multipliers nu with M y + B' nu = rhs and B y = eq."""
        y = self.lu.solve(rhs)
        nu = self.schur @ (self.Bs @ y - eq)
        return y - self.MB @ nu, nu

    def positive(self, w):
        self.lib.split(len(self.size), ptr(self.size), ptr(self.start), ptr(w), ptr(self.buffer), *self.lapack)
        return self.buffer.copy()

    def step(self, w, relax):
        s = self.positive(w)
        u = w - s
        y, nu = self.solve(self.At @ (s - u - self.const) - self.P.c[1:] / self.rho, self.beq)
        g = self.const + self.A @ y
        self.y, self.s, self.u, self.nu, self.g = y, s, u, nu, g
        return relax * g + (1 - relax) * s + u

    def dual(self, z, lam):
        """Constant term and mismatch of c - A'z - B'lam."""
        r = self.P.c - self.P.A.T @ z - self.P.B.T @ lam
        return r[0], r[1:]

    def polish(self, z, lam, steps):
        """Alternate between positive matrices and exactly matching the energy."""
        for _ in range(steps):
            z = self.positive(z)
            _, r = self.dual(z, lam)
            y, nu = self.solve(r, np.zeros(self.e))
            z = z + self.A @ y
            lam = lam + nu * self.eq_scale
        return z, lam

    def result(self):
        return -self.rho * self.u, -self.rho * self.nu * self.eq_scale

    def change(self, rho):
        self.w = self.s + self.u * (self.rho / rho)
        self.rho = rho

    @staticmethod
    def pieces(z, size):
        """The square matrices of the given sizes that z holds one after the other."""
        at = np.concatenate([[0], np.cumsum(np.asarray(size, dtype=np.int64)**2)])
        return [z[a:b].reshape(n, n) for a, b, n in zip(at, at[1:], size)]

    def split(self, z):
        return self.pieces(z, self.size)

    def run(self, iterations, w=None, relax=1.6, memory=15, every=50, log=print, seconds=1e9, floor=None):
        t0 = time.time()
        w = self.const.copy() if w is None else w
        F, D = np.empty((memory, len(w))), np.empty((memory, len(w)))       # the last changes of the residual f and of g, in a ring
        T, n, last, rejected = np.zeros((memory, memory)), 0, None, 0       # T = F F'
        for it in range(1, iterations + 1):
            g = self.step(w, relax)
            f = g - w
            size = np.linalg.norm(f)
            if last is not None and size > 2 * last[2]:
                rejected += 1
                w, last, n = last[1], None, 0
                continue
            if last is not None:
                k = n % memory; n += 1; m = min(n, memory)
                np.subtract(f, last[0], out=F[k]); np.subtract(g, last[1], out=D[k])
                T[k, :m] = T[:m, k] = F[:m] @ F[k]
                w = g - (np.linalg.solve(T[:m, :m] + 1e-10 * np.trace(T[:m, :m]) * np.eye(m), F[:m] @ f) @ D[:m])
            else:
                w = g
            last = (f, g, size)
            if it % every == 0 or it == iterations or time.time() - t0 > seconds:
                z, lam = self.result()
                r0, r = self.dual(z, lam)
                low = floor(self.split(z)) if floor else np.nan
                log(f"{it:5d} {time.time() - t0:6.0f}s energy {self.P.c[0] + self.P.c[1:] @ self.y:.6f} dual {r0:.6f} floor {low:.6f} step {size:.1e} "
                    f"primal {np.linalg.norm(self.g - self.s) / np.linalg.norm(self.s):.1e} dual {np.linalg.norm(r) / np.linalg.norm(self.P.c[1:]):.1e} rho {self.rho:.0e} rejected {rejected}", flush=True)
                self.w = g
                if time.time() - t0 > seconds: break
        self.w = g
        return self.result()
