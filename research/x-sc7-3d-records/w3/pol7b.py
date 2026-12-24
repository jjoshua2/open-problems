"""Smooth Slater-Jastrow-backflow state for 7 polarized electrons in the 3D cubic cell (Gamma), optionally with a
multi-determinant plane-wave expansion in place of the single Slater determinant.  JAX, float64.
Positions x in units of rs (as in research/dress-3d/jstate3.py, whose pair functions and capped three-electron field are reused);
energies in microhartree per electron.

log|psi| = U(x) + log|Phi(y)|,   y_i = x_i + sum_j [eta(r_ij) s_ij + flow sin(k d_ij)]   (backflow)
U = sum_pairs [ (rs/4) R e^{-R^2} + sum_w u_w e^{-tau/w^2} ] + sum shells p_s |rho_q|^2 + cap(three-electron field)
"""
import os, sys, itertools
import numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
PW = np.array([.34, .48, .68, .95, 1.35, 1.9, 2.7])
FW = np.array([.48, .68, .95, 1.35])

def waves(mmax):
    n = int(np.sqrt(mmax)); return np.array(sorted([w for w in itertools.product(range(-n, n + 1), repeat=3) if w > (0, 0, 0) and sum(a * a for a in w) <= mmax], key=lambda w: (sum(a * a for a in w), w)))
def ewald(L, D, al=None, mmax=60):
    from scipy.special import erfc
    al = al or 6. / L; k = 2 * np.pi / L; V = np.full(len(D), -np.pi / al**2 / L**3)
    for a in itertools.product((-1, 0, 1), repeat=3): q = np.sqrt(((D + L * np.array(a))**2).sum(1)); V += erfc(al * q) / q
    w = waves(mmax); q2 = k * k * (w**2).sum(1); return V + np.cos(k * D @ w.T) @ (8 * np.pi / L**3 * np.exp(-q2 / 4 / al**2) / q2)
def madelung(L, mmax=60):
    from scipy.special import erfc
    al = 6. / L; k = 2 * np.pi / L; v = -al / np.sqrt(np.pi) - np.pi / al**2 / L**3 / 2
    for a in itertools.product((-1, 0, 1), repeat=3):
        if any(a): q = L * np.sqrt(sum(b * b for b in a)); v += .5 * erfc(al * q) / q
    q2 = k * k * (waves(mmax)**2).sum(1); return v + (4 * np.pi / L**3 * np.exp(-q2 / 4 / al**2) / q2).sum()
def near(v, k): return (2 * (v * (1 + v / 6 + 2 * v * v / 45 + v**3 / 70 + 8 * v**4 / 1575 + 4 * v**5 / 2079)).sum(-1))**.5 / k
def cap(a, c): z = 1 + (a / c)**6; return a * z**(-1 / 6)

class Cell:
    def __init__(s, rs, vm=40):
        s.N, s.rs = N, float(rs); s.L = (4 * np.pi * N / 3)**(1 / 3); s.k = 2 * np.pi / s.L; s.K = 5e5 / N / rs**2
        s.eye = np.eye(N); s.off = 1 - s.eye; s.cusp = rs / 4
        w = waves(20); m = (w**2).sum(1); u = np.unique(m)
        s.sh = w[m <= u[7]]; s.shi = np.searchsorted(u, (s.sh**2).sum(1))
        s.orbn = np.array([q for q in w.tolist() if sum(a * a for a in q) == 1]); s.orb = s.orbn * s.k
        s.vw = waves(vm); star = [tuple(sorted(map(abs, q))) for q in s.vw.tolist()]; names = sorted(set(star)); ix = np.array([names.index(q) for q in star])
        D = np.random.default_rng(0).random((6000, 3)) * s.L; D[:1500] *= .15; v = 1 - np.cos(s.k * D); y = ewald(s.L, D) - 1 / near(v, s.k)
        c = np.cos(s.k * D @ s.vw.T); A = np.stack([c[:, ix == i].sum(1) for i in range(len(names))] + [np.ones(len(D))], 1); q = np.linalg.lstsq(A[::2], y[::2], rcond=None)[0]; s.verr = np.abs(A[1::2] @ q - y[1::2]).max(); s.vc = q[ix]
        s.v0 = q[-1] * N * (N - 1) / 2 + N * madelung(s.L) - s.vc.sum() * N / 2
        # refit the smooth remainder of the Ewald pair potential on a denser grid (verifier agreement ~1e-10 Ha)
        if os.environ.get("POTFIT", "dense") == "dense":
            rng = np.random.default_rng(1); D = rng.random((60000, 3)) * s.L; D[:15000] *= .25; D[15000:25000] *= .6
            v = 1 - np.cos(s.k * D); y = ewald(s.L, D, mmax=120) - 1 / near(v, s.k)
            c = np.cos(s.k * D @ s.vw.T); A = np.stack([c[:, ix == i].sum(1) for i in range(len(names))] + [np.ones(len(D))], 1)
            q = np.linalg.lstsq(A[::2], y[::2], rcond=None)[0]; s.verr = np.abs(A[1::2] @ q - y[1::2]).max(); s.vc = q[ix]
            s.v0 = q[-1] * N * (N - 1) / 2 + N * madelung(s.L, mmax=120) - s.vc.sum() * N / 2

def init(ci=None):
    z = np.zeros
    P = dict(u=z(len(PW)), h=z(len(PW)), p=z(8), fs=z(8), f0=z(()), fv=z((len(FW), 3)), ft=z((len(FW), 5)), flow=z(()))
    if CUSP_MODE == "rep": P["cusp"] = np.ones(())
    if ci is not None: P["c"] = np.asarray(ci, float)
    return P

def tau_of(C, d):
    v = 1 - jnp.cos(C.k * d); return (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / C.k**2

def svec(C, d):
    v = 1 - jnp.cos(C.k * d); return jnp.sin(C.k * d) * (1 + v / 3 + 2 * v * v / 15) / C.k

def three_body(C, P, x, S0):
    d = x[:, None] - x[None]; tau = tau_of(C, d); off = C.off; s0 = svec(C, d)
    r3 = np.sqrt(3.)
    T = jnp.stack([r3 * (s0[..., 0] * s0[..., 1]), r3 * (s0[..., 1] * s0[..., 2]), r3 * (s0[..., 0] * s0[..., 2]), (r3 / 2) * (s0[..., 0]**2 - s0[..., 1]**2), s0[..., 2]**2 - .5 * (s0[..., 0]**2 + s0[..., 1]**2)], -1)
    g = jnp.exp(-tau[..., None] / FW**2)
    a3 = P["f0"] + S0 @ P["fs"][C.shi]
    # vectors: Z_ij = sum_w g_w c_w . basis, summed over j for each i; square; two-electron diagonal removed
    Zv = jnp.einsum("ijwd,wd->ijd", g[..., None] * s0[..., None, :], P["fv"]) * off[..., None]
    Zt = jnp.einsum("ijwd,wd->ijd", g[..., None] * (s0 * s0).sum(-1)[..., None, None] * T[..., None, :], P["ft"]) * off[..., None]
    for Z in (Zv, Zt):
        F = Z.sum(1); a3 = a3 + 0.5 * ((F * F).sum() - (Z * Z).sum())
    return cap(a3, 1.5 * C.N / 14)

def backflow(C, P, x):
    d = x[:, None] - x[None]; tau = tau_of(C, d); s0 = svec(C, d)
    eta = (jnp.exp(-tau[..., None] / PW**2) * P["h"]).sum(-1)
    disp = eta[..., None] * s0 + P["flow"] * jnp.sin(C.k * d)
    return x + (disp * C.off[..., None]).sum(1)

CUSP_MODE = os.environ.get("CUSP", "rep")   # rep: repulsive tapered exponential cusp; old: (rs/4) R exp(-R^2); off: none
B_CUSP = float(os.environ.get("BCUSP", 2.0))   # b = B_CUSP / rs (1/bohr)
def cusp_pair(C, P, R):
    if CUSP_MODE == "off": return 0. * R
    if CUSP_MODE == "old": return C.cusp * R * jnp.exp(-R * R)
    b = B_CUSP                             # decay per rs-unit of R (b_phys = B_CUSP / rs)
    t = jnp.minimum(2 * R / C.L, 1.) ** 2
    cut = jnp.where(2 * R / C.L < 1., (1 - t)**3, 0.)
    amp = P["cusp"] if "cusp" in P else 1.
    return -amp * C.rs / (4 * B_CUSP) * jnp.exp(-b * R) * cut

def logU(C, P, x):
    d = x[:, None] - x[None]; tau = tau_of(C, d)
    R = jnp.sqrt(2 * tau + C.eye)
    u = (jnp.exp(-tau[..., None] / PW**2) * P["u"]).sum(-1) + cusp_pair(C, P, R)
    ph = C.k * x @ C.sh.T; co, si = jnp.cos(ph), jnp.sin(ph); S0 = co.sum(0)**2 + si.sum(0)**2 - N
    return .5 * (u * C.off).sum() + S0 @ P["p"][C.shi] + three_body(C, P, x, S0)

def single_det(C, y):
    th = y @ C.orb.T
    M = jnp.concatenate([jnp.ones((N, 1)), jnp.sqrt(2.) * jnp.cos(th), jnp.sqrt(2.) * jnp.sin(th)], 1)
    return jnp.linalg.slogdet(M)

def make_ci(K, D):
    Kv = jnp.asarray(np.asarray(K, float)); Dv = jnp.asarray(np.asarray(D, int))
    def Phi(y, c, k):
        pw = jnp.exp(1j * k * (y @ Kv.T))
        A = jnp.moveaxis(pw[:, Dv], 1, 0)
        return jnp.sum(c * jnp.linalg.det(A))
    return Phi

def logpsi(C, P, x, ci=None):
    y = backflow(C, P, x); U = logU(C, P, x)
    if ci is None:
        s, l = single_det(C, y); return U + l + jnp.where(s < 0, 1j * np.pi, 0.)
    return U + jnp.log(ci(y, P["c"], C.k))

def potential(C, x):
    d = x[:, None] - x[None]; v = 1 - jnp.cos(C.k * d)
    r_ = near(v + C.eye[..., None], C.k)
    ph = C.k * x @ C.vw.T
    V = .5 * (C.off / r_).sum() + .5 * ((jnp.cos(ph).sum(0)**2 + jnp.sin(ph).sum(0)**2) @ C.vc) + C.v0
    return 1e6 / N * V / C.rs

def make_local(C, ci=None):
    """returns local(P, x flat 21) -> (E_loc complex in uHa/e, log|psi|, phase)"""
    f = lambda P, z: logpsi(C, P, z.reshape(N, 3), ci)
    def one(P, z):
        lp = f(P, z)
        gr = jax.grad(lambda q: f(P, q).real)(z); gi = jax.grad(lambda q: f(P, q).imag)(z)
        H = jax.hessian(lambda q: f(P, q).real)(z); Hi = jax.hessian(lambda q: f(P, q).imag)(z)
        g = gr + 1j * gi; lap = jnp.trace(H) + 1j * jnp.trace(Hi)
        T = -C.K * (lap + (g * g).sum())
        return T + potential(C, z.reshape(N, 3)), lp
    return one
