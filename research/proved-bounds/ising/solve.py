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


def floor(P, Z, lam):
    """Lower bound per site from positive matrices and multipliers, in double precision."""
    r = P.c - P.moments_of(Z) - P.B.T @ lam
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
        self.M = M.tocsr()
        self.d = (M.diagonal() + 1e-9)**-.5                 # the variables of reduce.py have very different sizes
        lu = sla.splu((sp.diags(self.d) @ M @ sp.diags(self.d) + 1e-12 * sp.identity(self.m)).tocsc(), permc_spec="MMD_AT_PLUS_A",
                      diag_pivot_thresh=0, options=dict(SymmetricMode=True))
        self.inverse = lambda v: self.d * lu.solve(self.d * v)
        self.MB = np.stack([self.inverse(row.toarray().ravel()) for row in self.Bs], axis=1) if self.e else np.zeros((self.m, 0))
        schur = self.Bs @ self.MB
        self.schur = np.linalg.pinv((schur + schur.T) / 2, rcond=1e-7, hermitian=True)
        self.const = P.blocks_of(np.eye(1, len(P.keys))[0])
        self.beq = -np.asarray(self.Bs @ np.zeros(self.m)) - self.eq_scale * P.B[:, 0].toarray().ravel()
        self.rho = rho
        self.size = np.array([len(x) for Xb in self.const for x in Xb], dtype=np.int32)
        self.start = np.concatenate([[0], np.cumsum(self.size.astype(np.int64)**2)])
        self.buffer = np.empty(self.start[-1])
        self.lib = library("positive")
        self.lapack = pointer(cython_lapack, "dsyevd"), pointer(cython_blas, "dgemm")

    def solve(self, rhs, eq):
        """Moments y and multipliers nu with M y + B' nu = rhs and B y = eq."""
        y, nu = np.zeros(self.m), np.zeros(self.e)
        for _ in range(2):                                  # the second round refines the first
            z = self.inverse(rhs - self.M @ y - self.Bs.T @ nu)
            step = self.schur @ (self.Bs @ (y + z) - eq)
            y, nu = y + z - self.MB @ step, nu + step
        return y, nu

    def repair(self, Z, lam):
        """Remove the mismatch exactly by a least-squares step, then lift the blocks to positive again.

        Lifting by d I costs d times the trace of the Gram blocks, which are moments themselves."""
        P = self.P
        for _ in range(2):
            low, r = floor(P, Z, lam)
            y, nu = self.solve(r[1:], np.zeros(self.e))
            step = P.blocks_of(np.concatenate([[0.0], y]))
            Z = [[a + b for a, b in zip(x, y)] for x, y in zip(Z, step)]
            lam = lam + nu * self.eq_scale
        jobs = [(b, k) for b in range(len(Z)) for k in range(len(Z[b]))]
        least = [np.linalg.eigvalsh((Z[b][k] + Z[b][k].T) / 2)[0] for b, k in jobs]
        lift = np.array([max(1e-12 - w, 0) for w in least])      # leaves room for the Cholesky factor in proof.py
        block = np.array([b for b, _ in jobs])
        best = None
        # one lift per matrix, or one per block: then only operators at the same place meet
        for d in (lift, np.array([lift[block == b].max() for b in block])):
            new = [[z.copy() for z in Zb] for Zb in Z]
            for (b, k), x in zip(jobs, d):
                new[b][k] += x * np.eye(len(new[b][k]))
            low = floor(P, new, lam)[0]
            if best is None or low > best[0]:
                best = low, new, lam
        return best

    def polish(self, Z, lam, steps):
        """Alternate between exactly matching the energy and positive matrices; recovers most of the lift."""
        P = self.P
        for _ in range(steps):
            w = self.flat(Z)
            self.lib.split(len(self.size), ptr(self.size), ptr(self.start), ptr(w), ptr(self.buffer), *self.lapack)
            Z = self.view(self.buffer.copy())
            y, nu = self.solve(floor(P, Z, lam)[1][1:], np.zeros(self.e))
            Z = [[a + b for a, b in zip(x, s)] for x, s in zip(Z, P.blocks_of(np.concatenate([[0.0], y])))]
            lam = lam + nu * self.eq_scale
        return Z, lam

    def step(self, w, relax):
        """One Douglas-Rachford step on w = S + U."""
        P = self.P
        view = self.view
        self.lib.split(len(self.size), ptr(self.size), ptr(self.start), ptr(w), ptr(self.buffer), *self.lapack)
        s = self.buffer.copy()
        u = w - s
        d = view(s - u - self.flat_const)
        y, nu = self.solve(P.moments_of(d)[1:] - P.c[1:] / self.rho, self.beq)
        self.y = np.concatenate([[1.0], y])
        G = P.blocks_of(self.y)
        g = self.flat(G)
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
        """Positive matrices and multipliers proposed by the last step."""
        z = -self.rho * self.u
        return self.view(z), -self.rho * self.nu * self.eq_scale

    def change(self, rho):
        """New penalty; the proposed certificate -rho U stays the same."""
        self.w = self.s + self.u * (self.rho / rho)
        self.rho = rho

    def run(self, iterations, relax=1.5, memory=12, log=print, every=100, seconds=1e9, w=None, goal=0):
        """goal: stop when the repaired floor is this close to the solver's own dual value."""
        P = self.P
        start = time.time()
        self.flat_const = self.flat(self.const)
        weight = np.concatenate([np.full(x.size, t**.5) for wt, b in zip(P.weights, self.const) for x, t in zip(b, wt)])
        self.w = w = self.flat_const.copy() if w is None else w
        last, rejected, used, head = None, 0, 0, 0
        dF, dG, gram = np.empty((memory, w.size)), np.empty((memory, w.size)), np.zeros((memory, memory))
        self.best = None
        for it in range(1, iterations + 1):
            g = self.step(w, relax)
            f = g - w
            wf = weight * f
            size = np.linalg.norm(wf)
            if last is not None and size > 2 * last[2]:      # the extrapolation went wrong: go back to the plain step
                rejected += 1
                w, last, used, head = last[1], None, 0, 0
                continue
            if last is not None:
                i = head % memory
                np.subtract(wf, last[0], out=dF[i])
                np.subtract(g, last[1], out=dG[i])
                head, used = head + 1, min(used + 1, memory)
                gram[i, :used] = gram[:used, i] = dF[:used] @ dF[i]
            last = (wf, g, size)
            if used:
                A = gram[:used, :used]
                coef = np.linalg.solve(A + 1e-10 * np.trace(A) * np.eye(used), dF[:used] @ wf)
                w = g - coef @ dG[:used]
            else:
                w = g
            if it % every == 0 or it == iterations or time.time() - start > seconds:
                Z, lam = self.result()
                r = floor(P, Z, lam)[1]
                low, *cert = self.repair(Z, lam)
                if self.best is None or low > self.best[0]:
                    self.best = (low, *cert)
                rp = np.linalg.norm(weight * (self.g - self.s)) / np.linalg.norm(weight * self.s)
                rd = np.linalg.norm(r[1:]) / np.linalg.norm(P.c)
                log(f"{it:6d} {time.time()-start:7.0f}s energy {P.c @ self.y:.7f} dual {r[0]:.7f} floor {low:.7f} "
                    f"step {size:.2e} primal {rp:.1e} dual {rd:.1e} rho {self.rho:.1e} rejected {rejected}", flush=True)
                self.w = g
                if time.time() - start > seconds or r[0] - low < goal:
                    break
        return self.best
