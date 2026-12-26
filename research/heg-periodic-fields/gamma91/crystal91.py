"""Pinned all-up HEG2D, N=91, rs=40, Gamma. Build with gamma91/build91.py.

The interface follows day/plane.py. Coordinates are Cartesian lengths divided
by rs. ev(x, 2) gives log|Psi|, sign, trace of Hessian(log|Psi|), cancellation
factor, Ewald potential in microHa/e and flattened gradient(log|Psi|). Mode 1
skips the potential. Mode 0 is for values and gradients only. kinetic(z) applies
-K*(trace + squared gradient) where K = 1e6/(2*N*rs**2).

Parameters are a mutable float64 vector in the day format (Python slices).
   0  Gaussian precision in exp(-p[0]*r^2/2), quintic taper to L/2.
   1:19  charge and spin radial weights, only their sum matters here.
   19:42, 42:73  the dipole and augmented gates in response/build.py.
   73:81  polynomial backflow. Keep 81:89 tied on export. All pairs use 73:81.
   89:95  mixed amplitudes, 95:98 mixed backflow, 98 amplitude center.
   99:105  N_up, polynomial cutoff, 0 (Gamma), 0, 0, 1 (like-spin cusp).
The pair cusp prefactor in scaled units is rs/3. Both response gates treat
all spins alike. Fixed-length offsets 39,72,98 are extensive.

Use Crystal91() for the WCfm32 initialization (no Fourier term). A target
model is a dictionary or a stem under day/data, containing n, rs, spin,
and optionally params, basis={mesh:91, cut:1.3}, names, w. Its params and w
are used as supplied at the target density. The optional 64 and 128 meshes
interpolate coefficients on the 91-cell reciprocal vectors, preserving the
normalization of day/densities.py. Transfer scaling belongs to the caller.
"""
import ctypes as ct
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from densities import Basis, interpolate
from run import State

N = 91
RS = 40
U = np.array([[9, 1], [-1, 10]], dtype=np.int64)
LIB = Path("work/gamma91")


def geometry91():
    """Cartesian row vectors. Integer residues give a stable determinant sign."""
    L = np.sqrt(2*N*np.pi/np.sqrt(3)) * np.array([[1., 0.], [.5, np.sqrt(.75)]])
    unit = np.linalg.solve(U, L)
    # Keep rows a such that a @ U^-1 lies in [0,1)^2, with exact integer tests.
    a = np.array(list(product(range(-16, 17), repeat=2)), dtype=np.int64)
    residue = a @ np.array([[10, -1], [1, 9]], dtype=np.int64)
    keep = ((residue >= 0) & (residue < N)).all(1)
    site = np.ascontiguousarray(a[keep] @ unit)
    assert site.shape == (N, 2) and np.array_equal(site[0], [0., 0.])
    np.testing.assert_allclose(U @ unit, L, atol=1.e-13, rtol=0)
    np.testing.assert_allclose(np.linalg.det(unit), np.pi, atol=1.e-13, rtol=0)
    return L, unit, site


@lru_cache(None)
def _geometry(n, cut):
    # Same labels as day/densities.geometry, without instantiating the old
    # native State(64/128). Rotate the pair symmetry wedge with the crystal.
    if n == N:
        L, unit, _ = geometry91()
    else:
        assert n in (64, 128)
        unit = np.array([[1., 0.], [.5, np.sqrt(.75)]])*np.sqrt(2*np.pi/np.sqrt(3))
        mat = np.array([[12, -8], [-2, 12]]) if n == 128 else np.eye(2)*8
        L = mat @ unit
    B = np.ascontiguousarray(2*np.pi*np.linalg.inv(L.T))
    star = 2*np.pi*np.linalg.inv(unit.T)
    G = np.linalg.norm(star[0])
    phi = np.arctan2(unit[0, 1], unit[0, 0])
    g = np.array(list(product(range(-32, 33), repeat=2)))
    r = np.linalg.norm(g @ B, axis=1)
    g = g[(r > 0) & (r < G*cut+1.e-8)].astype(np.int32)
    assert abs(g).max() < 32
    q = g @ B
    index = {tuple(k): i for i, k in enumerate(g)}
    terms = {"pair": [], "tri": []}
    for a, k in enumerate(g):
        if tuple(k) < (0, 0):
            continue
        theta = np.arctan2(q[a, 1], q[a, 0])-phi
        angle = abs((theta+np.pi/6) % (np.pi/3)-np.pi/6)
        r = np.linalg.norm(q[a])
        u = r/G*np.array([np.cos(angle), np.sin(angle)])
        terms["pair"].append((tuple(np.round(u, 10)), a, index[tuple(-k)], -1,
                              1/(n*r**1.5)))
    for v in (star[0], star[1], star.sum(0)):
        h = np.rint(v @ np.linalg.inv(B)).astype(int)
        c = index[tuple(h)]
        assert np.linalg.norm(q[c]-v) < 1.e-8
        for a, k in enumerate(g):
            b = index.get(tuple(-k-h))
            if b is None or a > b:
                continue
            t = (q[a]-q[b])*.5
            u = np.abs([t @ v, t @ np.array([-v[1], v[0]])])/G**2
            scale = (.5 if a == b else 1.)/n**2
            terms["tri"].append((tuple(np.round(u, 10)), a, b, c, scale))
    return B, g, q, terms


class Basis91(Basis):
    """Quadratic and Bragg-triangle fields on this Gamma torus only."""
    def __init__(self, n=N, cut=1.3, mesh=N):
        if n != N or mesh not in (64, N, 128) or not 1.1 <= cut <= 1.8:
            raise ValueError((n, cut, mesh))
        self.n, self.cut, self.mesh = n, cut, mesh
        self.B, self.g, self.q, terms = _geometry(n, cut)
        self.names, lines = [], []
        for kind, group in terms.items():
            points = sorted({item[0] for item in _geometry(mesh, cut)[-1][kind]})
            offset = len(self.names)
            self.names.extend(f"{kind}_{x:.10f}_{y:.10f}" for x, y in points)
            if mesh == N:
                lookup = {v: i for i, v in enumerate(points)}
                mapping = ([(lookup[t[0]], 1.)] for t in group)
            else:
                mapping = interpolate(points, [t[0] for t in group])
            for (_, a, b, c, scale), row in zip(group, mapping, strict=True):
                assert abs(sum(v for _, v in row)-1) < 1.e-7
                lines.extend((offset+j, a, b, c, scale*v) for j, v in row)
        z = np.array(sorted(lines))
        self.term = np.ascontiguousarray(z[:, :4], dtype=np.int32)
        self.coef = z[:, 4].copy()
        self.lib = ct.CDLL(str(LIB/"density.so")).density
        I, V = ct.c_int, ct.c_void_p
        self.lib.argtypes = [I, I, I, V, V, V, I, I, V, V, V, V, V]
        self.lib.restype = None


def default_params():
    model = json.loads(Path("competition/data/WCfm32.json").read_text())
    p = np.zeros(105)
    p[:101] = model["history"][-1]["p"]
    p[1:19] *= np.sqrt(RS/32)
    p[[39, 72, 98]] *= N/64
    p[99], p[104] = N, 1
    return p


class Crystal91(State):
    def __init__(self, fit=None, fast=True):
        # Plane's fast/slow distinction concerns spin projection only. Here the
        # same full 91x91 polarized determinant is used for both settings.
        self.n, self.d, self.rs, self.tw, self.up = N, 2, RS, 0, N
        self.spin, self.pure, self.original = "polar", False, False
        self.m, self.method, self.keep = N//2, "assign", 0
        self.fit, self.fast = fit, fast
        self.domain = self.elastic = None
        self.K = 5.e5/(N*RS**2)
        self.L, self.unit, self.site = geometry91()
        self.cell, self.inv = self.unit.copy(), np.linalg.inv(self.L)
        self.order, self.q = 1, np.array([[0., 1.]])
        self.fn = ct.CDLL(str(LIB/"polar91.so")).batch
        I, V = ct.c_int, ct.c_void_p
        self.fn.argtypes = [I, ct.c_double, V, V, I, V, V, V, I]
        self.fn.restype = None
        model = {}
        if fit is not None:
            model = fit if isinstance(fit, dict) else json.loads(
                Path("day/data", str(fit)+".json").read_text())
            if (model["n"], model["rs"], model["spin"], model.get("tw", 0)) != (N, RS, "polar", 0):
                raise ValueError("Expected a polarized Gamma 91/40 target model")
            if any(k in model for k in ("pattern", "elastic", "ceiling", "inverseWidth")):
                raise ValueError("Unsupported additional field in model")
        self.p = np.array(model["params"], dtype=np.float64, copy=True) if "params" in model else default_params()
        if (self.p.shape != (105,) or not np.isfinite(self.p).all() or self.p[0] <= 0 or
                self.p[40] <= 0 or self.p[99] != N or not 0 < self.p[100] <= 6 or
                self.p[101:105].tolist() != [0., 0., 0., 1.]):
            raise ValueError("Invalid 91-electron Gamma parameter vector")
        self.basis = Basis91(**model.get("basis", {}))
        if "w" in model:
            if self.basis.names != model["names"]:
                raise ValueError("Fourier mesh and feature names differ")
            self.w = np.array(model["w"], dtype=np.float64, copy=True)
            if self.w.shape != (len(self.basis.names),) or not np.isfinite(self.w).all():
                raise ValueError("Invalid Fourier coefficients")
        else:
            self.w = np.zeros(len(self.basis.names))

    def ev_native(self, x, mode=0):
        return State.ev(self, x, mode)

    def ev(self, x, mode=0):
        z = self.ev_native(x, mode)
        if np.any(self.w):
            a = self.basis.ev(x, self.w)
            z[:, 0] += a[:, 0]
            z[:, 2] += a[:, 1]
            z[:, 5:] += a[:, 2:]
        return z
