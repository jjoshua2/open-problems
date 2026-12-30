"""Alternating-direction solver for the relaxation in relax.py.

It only proposes a certificate: real-space coefficients Z of the Gram entries (one number per symmetry class of
entries) and multipliers of the equalities. proof.py decides what they prove.
"""
import ctypes
import time
from relax import library, ptr
import numpy as np
import scipy.linalg
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.linalg import cython_blas, cython_lapack


def pointer(module, name):
    """Address of a LAPACK or BLAS routine that scipy ships."""
    capsule = module.__pyx_capi__[name]
    api = ctypes.pythonapi
    api.PyCapsule_GetName.restype, api.PyCapsule_GetName.argtypes = ctypes.c_char_p, [ctypes.py_object]
    api.PyCapsule_GetPointer.restype, api.PyCapsule_GetPointer.argtypes = ctypes.c_void_p, [ctypes.py_object, ctypes.c_char_p]
    return ctypes.c_void_p(api.PyCapsule_GetPointer(capsule, api.PyCapsule_GetName(capsule)))


def floor(P, z, lam):
    """Lower bound per site if all Z(k) are positive, and the coefficients that do not cancel."""
    r = P.c - P.moments([b.count * x for b, x in zip(P.blocks, z)]) - P.B.T @ lam
    return r[0] - abs(r[1:]).sum(), r


class Solver:
    def __init__(self, P, rho, same=None):
        """same: a solver for the same relaxation on another grid of momenta; its factorization is used again."""
        self.P, self.rho = P, rho
        if same:
            self.m, self.e, self.eq_scale, self.Bs, self.lu, self.schur, self.beq = same.m, same.e, same.eq_scale, same.Bs, same.lu, same.schur, same.beq
        else:
            self.factorize()
        N = P.normal()
        self.one, self.corner = np.asarray(N[1:, 0].todense()).ravel(), N[0, 0]
        self.shapes = [s for b in P.blocks for s in b.shapes()]
        self.size = np.array([n for n, _, _ in self.shapes], dtype=np.int32)
        self.begin = np.concatenate([[0], np.cumsum(self.size.astype(np.int64)**2)])
        self.weight = np.concatenate([np.full(n * n, s**.5) for n, s, _ in self.shapes])
        self.buffer = np.empty(self.begin[-1])
        self.lib = library("positive")
        self.lapack = pointer(cython_lapack, "dsyevd"), pointer(cython_blas, "dgemm")

    def factorize(self):
        P = self.P
        M = P.normal()[1:, 1:]
        B = P.B[:, 1:]
        self.m, self.e = M.shape[0], B.shape[0]
        self.eq_scale = 1 / np.sqrt(np.asarray(B.multiply(B).sum(axis=1)).ravel())
        self.Bs = (sp.diags(self.eq_scale) @ B).tocsr()
        self.lu = sla.splu(M + 1e-7 * sp.identity(self.m, format="csc"), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0,
                           options=dict(SymmetricMode=True))
        schur, step = np.empty((self.e, self.e)), max(1, min(100, int(6e7 / max(self.m, 1))))
        for i in range(0, self.e, step):
            schur[:, i:i + step] = self.Bs @ self.lu.solve(self.Bs[i:i + step].T.toarray())
        try:                                    # the rows are independent, so this should work
            schur[np.diag_indices(self.e)] += 1e-11 * np.trace(schur) / self.e
            self.schur = scipy.linalg.cho_factor(schur, lower=True, overwrite_a=True, check_finite=False)
        except np.linalg.LinAlgError:
            raise RuntimeError("the equalities are not independent")
        self.beq = -self.eq_scale * P.B[:, 0].toarray().ravel()

    def solve(self, rhs, eq):
        """Moments y and multipliers nu with M y + B' nu = rhs and B y = eq."""
        nu = scipy.linalg.cho_solve(self.schur, self.Bs @ self.lu.solve(rhs) - eq, check_finite=False)
        return self.lu.solve(rhs - self.Bs.T @ nu), nu

    def flat(self, X):
        return np.concatenate([np.asarray(x).ravel() for x in X])

    def view(self, a):
        return [a[i:i + n * n].reshape(n, n) for i, n in zip(self.begin, self.size)]

    def positive(self, w):
        self.lib.split(len(self.size), ptr(self.size), ptr(self.begin), ptr(w), ptr(self.buffer), *self.lapack)
        return self.buffer.copy()

    def step(self, w, relax):
        """One Douglas-Rachford step on w = S + U."""
        P = self.P
        s = self.positive(w)
        u = w - s
        e = P.collect(self.view(s - u))
        y, nu = self.solve(P.moments(e)[1:] - self.one - P.c[1:] / self.rho, self.beq)
        self.y, self.nu = np.concatenate([[1.0], y]), nu
        # kept entries follow the moments, free entries stay as they are
        near = [f - x / b.size for b, f, x in zip(P.blocks, P.forms(self.y), e)]
        g = s - u + self.flat(P.matrices(near))
        self.s, self.u, self.g = s, u, g
        return relax * g + (1 - relax) * s + u

    def result(self):
        e = self.P.collect(self.view(-self.rho * self.u))
        return [x / b.size for b, x in zip(self.P.blocks, e)], -self.rho * self.nu * self.eq_scale

    def state(self):
        """Gram and dual matrices of the last step, to start a neighbouring problem from."""
        return np.stack([self.s, self.rho * self.u])

    def start_from(self, state, factors=None):
        """factors: for each block, new scales of the operators divided by those of the state."""
        gram, dual = (self.view(x.copy()) for x in state)
        i = 0
        for b, f in zip(self.P.blocks, factors or ()):
            f = np.append(f, 1.0)                                # the last one is for the identity
            for _, _, own in b.shapes():
                g = f[own]
                gram[i] *= g[:, None] * g
                dual[i] /= g[:, None] * g
                i += 1
        return self.flat(gram) + self.flat(dual) / self.rho

    def start_at(self, gram, z):
        """A starting point with these Gram matrices and weights, for instance after a change of the momentum grid."""
        return self.flat(gram) - self.flat(self.P.matrices(z)) / self.rho

    def repair(self, z, lam, target=None):
        """Remove the mismatch by a least-squares step; with a target, also bring the floor to this value."""
        for _ in range(2):
            _, r = floor(self.P, z, lam)
            (y, nu), first = self.solve(r[1:], np.zeros(self.e)), 0.0
            if target is not None:
                y1, nu1 = self.solve(-self.one, self.beq)              # answer to one unit of the constant
                first = (r[0] - target - self.one @ y + self.beq @ nu) / (self.corner + self.one @ y1 - self.beq @ nu1)
                y, nu = y + first * y1, nu + first * nu1
            z = [a + b for a, b in zip(z, self.P.forms(np.concatenate([[first], y])))]
            lam = lam + nu * self.eq_scale
        return z, lam

    def lift(self, z, lam):
        """The floor after adding to each block the multiple of the identity that makes it positive on the search grid."""
        P, total, X = self.P, [], iter(self.P.matrices(z))
        low = floor(P, z, lam)[0]
        for b, A in zip(P.blocks, P.A):
            least = min(np.linalg.eigvalsh(next(X))[0] for _ in b.shapes())
            d = max(-least, 0) + 1e-13
            i, j, r = b.rows
            own = (i == j) & (r == 0).all(axis=1)
            v = np.concatenate([np.where(own, b.count[:b.kept], 0.0), np.zeros(len(b.count) - b.kept)])
            total.append(d * (abs(A.T @ v).sum() + b.one / b.star[0]))
        return low - sum(total), total

    def polish(self, z, lam, steps, margin=0.0, target=None, memory=8):
        """Alternate between matrices with eigenvalues above `margin` and exact cancellation; recovers most of the lift.
        The margin leaves room for the momenta between those of the search grid. The steps are accelerated like in `run`;
        mixtures of points that cancel exactly cancel exactly too."""
        P = self.P
        shift = margin * self.flat([np.eye(n) for n in self.size])
        cut = np.cumsum([len(x) for x in z])
        weight = np.concatenate([np.sqrt(b.count) for b in P.blocks] + [np.zeros(len(lam))])
        x, last, dF, dG = np.concatenate(z + [lam]), None, [], []
        for _ in range(steps):
            *z, lam = np.split(x, cut)
            e = P.collect(self.view(self.positive(self.flat(P.matrices(z)) - shift) + shift))
            z, lam = self.repair([v / b.size for b, v in zip(P.blocks, e)], lam, target)
            g = np.concatenate(z + [lam])
            f = weight * (g - x)
            size = np.linalg.norm(f)
            if last is not None and size > 1.5 * last[2]:
                x, last, dF, dG = last[1], None, [], []
                continue
            if last is not None:
                dF.append(f - last[0]); dG.append(g - last[1])
                dF, dG = dF[-memory:], dG[-memory:]
            last, x = (f, g, size), g
            if dF:
                F = np.array(dF)
                A = F @ F.T
                x = g - np.linalg.solve(A + 1e-10 * np.trace(A) * np.eye(len(A)), F @ f) @ np.array(dG)
        *z, lam = np.split(last[1] if last else x, cut)
        return z, lam

    def change(self, rho):
        """New penalty; the proposed certificate -rho U stays the same."""
        self.w = self.s + self.u * (self.rho / rho)
        self.rho = rho

    def run(self, iterations, relax=1.5, memory=20, log=print, every=100, seconds=1e9, w=None):
        P, weight = self.P, self.weight
        start = time.time()
        if w is None:
            w = self.flat(P.matrices([np.asarray(A[:, 0].todense()).ravel() for A in P.A]))
        self.w, last, rejected = w, None, 0
        F, G, A, used = np.empty((memory, len(w))), np.empty((memory, len(w))), np.zeros((memory, memory)), 0
        for it in range(1, iterations + 1):
            g = self.step(w, relax)
            f = g - w
            size = np.linalg.norm(weight * f)
            if last is not None and size > 2 * last[2]:      # the extrapolation went wrong: go back to the plain step
                rejected += 1
                w, last, used = last[1], None, 0
                continue
            if last is not None:                             # the newest differences replace the oldest ones
                i, n = used % memory, min(used + 1, memory)
                np.multiply(weight, f - last[0], out=F[i])
                np.subtract(g, last[1], out=G[i])
                A[i, :n] = A[:n, i] = F[:n] @ F[i]
                used += 1
            last = (f, g, size)
            w = g
            if used:
                n = min(used, memory)
                coef = np.linalg.solve(A[:n, :n] + 1e-10 * np.trace(A[:n, :n]) * np.eye(n), F[:n] @ (weight * f))
                w = g - coef @ G[:n]
            if it % every == 0 or it == iterations or time.time() - start > seconds:
                z, lam = self.repair(*self.result())
                low = self.lift(z, lam)[0]
                gap = np.linalg.norm(weight * (self.g - self.s)) / np.linalg.norm(weight * self.s)
                log(f"{it:6d} {time.time()-start:7.0f}s energy {P.c @ self.y:.6f} floor {low:.6f} step {size:.1e} gap {gap:.1e} "
                    f"rho {self.rho:.1e} rejected {rejected}", flush=True)
                self.w = g
                if time.time() - start > seconds:
                    break
        return self.repair(*self.result())
