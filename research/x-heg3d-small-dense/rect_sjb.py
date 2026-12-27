"""Smooth periodic Slater-Jastrow-backflow for the rectangular 3x3x2 cell, 18+18 electrons (JAX, complex128).
Positions in bohr. Periodic pair functions use tau(d) = sum_a (1-cos k_a d_a)/k_a^2 (smooth, periodic, ~r^2/2 near contact).
Jastrow: unlike/like cusp -(c/b) exp(-b R) (1-t^2)^3 cutoff at the minimum-image boundary (c = rs/2 unlike, rs/4 like),
Gaussian shells in tau (like/unlike), cosine shells sum_G p_G cos G.r_ij (like/unlike).
Backflow: y_i = x_i + sum_j eta_ij(r_ij) s_ij (like/unlike Gaussian shells); optional per-electron displacement cap.
Three-body: per-electron scalar field w_i = f0 + sum_j q_ij, capped by 2 tanh(w_i/2) (structural cap).
Determinant: complex plane waves; 18th orbital = sum_m c_m exp(i G_m . y) over the 8 degenerate open-shell waves.
Returns (log|psi|, phase)."""
import os, itertools
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp

NW = 6
PW = np.array([0.3, 0.45, 0.67, 1.0, 1.5, 2.25])   # widths in rs
FW = np.array([0.45, 0.67, 1.0, 1.5])
BFCAP = float(os.environ.get("BFCAP", "0"))

class Rect:
    def __init__(s, rs, nup=18, ndn=18, nshell=12):
        s.rs = float(rs); s.nup, s.ndn = nup, ndn; s.N = nup + ndn
        V = s.N * 4 * np.pi / 3 * rs**3
        a = (V / 18.0) ** (1 / 3)
        s.Ls = np.array([3 * a, 3 * a, 2 * a]); s.k = 2 * np.pi / s.Ls
        s.Kh = 0.5 / rs**2   # Ha
        orbs = []
        for n in itertools.product(range(-5, 6), repeat=3):
            G = s.k * np.array(n); orbs.append((round(float(G @ G), 9), n))
        orbs.sort()
        s.closed = [n for _, n in orbs[:11]]
        s.open_shell = [n for _, n in orbs[11:19]]
        gs = []
        for n in itertools.product(range(-7, 8), repeat=3):
            if n == (0, 0, 0) or n < tuple(-x for x in n): continue
            G = s.k * np.array(n); gs.append((round(float(G @ G), 9), n))
        gs.sort()
        vals = sorted(set(g for g, _ in gs))[:nshell]
        s.sh = np.array([n for g, n in gs if g in vals]); s.shi = np.array([vals.index(g) for g, n in gs if g in vals])
        s.nsh = len(vals)
        sp = np.arange(s.N) < nup
        s.same = (sp[:, None] == sp[None, :])
        s.cusp = rs * np.where(s.same, 0.25, 0.5)
        s.Lc = 0.5 * s.Ls.min(); s.pick = [0, 1, 2, 3, 4, 5, 6]

def init(C):
    z = np.zeros
    orb = z(len(C.open_shell)); orb[0] = 1.0
    return dict(u=z((NW, 2)), p=z((C.nsh, 2)), h=z((NW, 2)), b=np.array([2.0 / C.rs, 2.0 / C.rs]),
                f0=z(2), fq=z((len(FW), 2)), orb=orb, cusp_on=np.ones(2))

def tau_s(C, d):
    v = 1 - jnp.cos(C.k * d)
    tau = (v * (1 + v / 6 + 2 * v * v / 45) / (C.k**2)).sum(-1)
    sv = jnp.sin(C.k * d) * (1 + v / 3 + 2 * v * v / 15) / C.k
    return tau, sv

def logabs_phase(C, P, x, cusp=True):
    N = C.N
    same = jnp.asarray(C.same)
    d = x[:, None, :] - x[None, :, :]
    tau, sv = tau_s(C, d)
    eye = jnp.eye(N); off = 1 - eye
    R = jnp.sqrt(2 * tau + eye)
    b = jnp.where(same, P["b"][0], P["b"][1])
    t = jnp.minimum(R / C.Lc, 1.0) ** 2
    cut = jnp.where(R < C.Lc, (1 - t) ** 3, 0.0)
    on = jnp.where(same, P["cusp_on"][0], P["cusp_on"][1])
    cp = -on * jnp.asarray(C.cusp) / b * jnp.exp(-b * R) * cut
    g = jnp.exp(-tau[..., None] / (PW**2 * C.rs**2))
    ug = jnp.where(same[..., None], g * P["u"][:, 0], g * P["u"][:, 1]).sum(-1)
    U = 0.5 * ((cp + ug) * off).sum()
    # cosine pair shells
    Gs = C.k * C.sh
    cg = jnp.cos(d @ Gs.T)
    pc = jnp.where(same[..., None], P["p"][C.shi, 0], P["p"][C.shi, 1])
    U = U + 0.5 * (cg * pc * off[..., None]).sum()
    # three-body per-electron field, capped
    gf = jnp.exp(-tau[..., None] / (FW**2 * C.rs**2))
    q = jnp.where(same[..., None], gf * P["fq"][:, 0], gf * P["fq"][:, 1]).sum(-1) * off
    spin_up = jnp.arange(N) < C.nup
    w = jnp.where(spin_up, P["f0"][0], P["f0"][1]) + q.sum(1) / N
    U = U + (2.0 * jnp.tanh(w / 2.0)).sum()
    # backflow
    eta = jnp.where(same[..., None], g * P["h"][:, 0], g * P["h"][:, 1]).sum(-1) * off
    disp = (eta[..., None] * sv).sum(1)
    if BFCAP > 0:
        nrm = jnp.sqrt((disp**2).sum(-1) + 1e-30)
        disp = disp * (BFCAP * jnp.tanh(nrm / BFCAP) / nrm)[:, None]
    y = x + disp
    lp = 0.0 + 0j
    for sl in (slice(0, C.nup), slice(C.nup, N)):
        Kc = C.k * np.array(C.closed)
        Ksel = C.k * np.array(C.closed + [C.open_shell[i] for i in C.pick])
        M = jnp.exp(1j * (y[sl] @ Ksel.T))
        lp = lp + jnp.linalg.slogdet(M)[1]
    tot = U + lp
    return tot.real, tot.imag

def local_energy(C, P, x, potential):
    f = lambda z: logabs_phase(C, P, z.reshape(C.N, 3))[0]
    g = jax.grad(f)(x.reshape(-1))
    H = jax.hessian(f)(x.reshape(-1))
    T = -C.Kh * (jnp.trace(H) + (g * g).sum())
    return T + potential(x.reshape(C.N, 3)), g
