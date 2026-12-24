"""Polarized 3D bcc 27-electron Slater-Jastrow-backflow + capped three-body state, JAX float64.
Coordinates in units of rs (lengths scale with rs); energies reported in microhartree per electron.
Cell: verifier bcc lattice vectors L = s * [[-.5,.5,.5],[.5,-.5,.5],[.5,.5,-.5]] / rs.
"""
import os, sys, itertools
import numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import continuum as cn

N = 27
PW = np.array([.34, .48, .68, .95, 1.35, 1.9, 2.7])      # pair / backflow Gaussian widths (rs units)
FW = np.array([.48, .68, .95, 1.35])                     # three-body widths

def minimg(C, d):
    """True nearest lattice image (2026-12-24 fix): rounding fractional coordinates picks the image inside the
    centred primitive parallelepiped, whose faces lie at 0.71 * (nearest lattice length / 2) for this bcc cell, so the
    image switched inside the cutoff radius and psi jumped. Here all 27 neighbour images are compared."""
    f = d @ C.Ainv
    d = (f - jnp.floor(f)) @ C.A      # wrap into the primitive cell first, so inputs outside the cell (twist gate) work
    cand = d[..., None, :] - C.IMGS
    k = jnp.argmin((cand ** 2).sum(-1), axis=-1)
    return jnp.take_along_axis(cand, k[..., None, None], axis=-2)[..., 0, :]

class Cell:
    def __init__(s, rs, nsh=8, lat="bcc"):
        s.N, s.rs = N, float(rs); s.lat = lat
        cell = cn.make_cell(3, lat, N, 0, rs)
        s.A_bohr = np.array(cell.A); s.A = s.A_bohr / rs          # rs units
        s.Ainv = np.linalg.inv(s.A)
        s.B = 2 * np.pi * np.linalg.inv(s.A).T                     # rows reciprocal vectors (1/rs units)
        s.L = abs(np.linalg.det(s.A)) ** (1 / 3)
        mm = np.array(list(itertools.product(range(-2, 3), repeat=3)), float) @ s.A
        ll = np.linalg.norm(mm, axis=1); s.dnn = ll[ll > 1e-9].min(); s.RC = 0.95 * s.dnn / 2
        s.IMGS = np.array(list(itertools.product((-1, 0, 1), repeat=3)), float) @ s.A
        s.RINS = s.dnn / 2                      # inradius of the bcc Wigner-Seitz cell = half shortest lattice vector
        s.RCUT = 0.95 * s.RINS                  # all real-space pair terms vanish C2 here                  # cube-equivalent side
        s.K = 5e5 / N / rs ** 2                                   # kinetic prefactor for uHa/e
        s.eye = np.eye(N); s.off = 1 - s.eye
        ku, kd, s.open = cn.occupied_k(cell)
        s.kocc = ku * rs                                          # 1/rs units
        # Jastrow k-shells: reciprocal vectors grouped by |G|^2, first nsh shells
        m = cn._grid(4, 3); G = m @ s.B; g2 = np.round((G ** 2).sum(1), 8)
        order = np.lexsort((np.arange(len(m)), g2)); 
        keep = g2 > 0
        # one of each +-G
        first = []
        for i in range(len(m)):
            nz = np.nonzero(m[i])[0]
            first.append(m[i][nz[0]] > 0 if len(nz) else False)
        first = np.array(first)
        sel = keep & first
        Gs = G[sel]; g2s = g2[sel]
        u = np.unique(g2s)[:nsh]
        pick = g2s <= u[-1] + 1e-9
        s.sh = Gs[pick]; s.shi = np.searchsorted(u, g2s[pick]); s.nsh = len(u)
        # verifier Ewald potential, tabulated as Fourier-free reference for checks
        s.ew = cn.Ewald.build(cell.A)
        s.vfun = s.ew.energy_fn(N)

def init(C, crystal=False):
    z = np.zeros
    P = dict(u=z(len(PW)), h=z(len(PW)), p=z(C.nsh), fs=z(C.nsh), f0=z(()), fv=z((len(FW), 3)), ft=z((len(FW), 5)),
             flow=z(()), cusp=np.ones(()))
    if crystal: P["la"] = np.array(np.log(0.5 * C.rs ** -1.5 * C.rs ** 2))  # alpha in 1/rs^2 units; start harmonic 1/2 rs^-3/2
    return P

def disp(C, x):
    """Minimum-image displacement (rs units), smooth inside the cell because every term carries a cutoff that
    vanishes with two zero derivatives at RC = 0.98 * (half the nearest lattice-vector length)."""
    return minimg(C, x[:, None] - x[None])

def cutoff(C, R):
    t = jnp.minimum(R / C.RC, 1.) ** 2
    return jnp.where(R < C.RC, (1 - t) ** 3, 0.)

def tau_of(C, d):
    dm = minimg(C, d); return (dm ** 2).sum(-1)

B_CUSP = float(os.environ.get("BCUSP", 2.0))
def cusp_pair(C, P, R):
    # repulsive parallel-spin cusp: d u / d r -> +1/4 (in bohr) as r -> 0; in rs units slope rs/4.
    b = B_CUSP
    t = jnp.minimum(R / C.RCUT, 1.) ** 2
    cut = jnp.where(R < C.RCUT, (1 - t) ** 3, 0.)
    return -P["cusp"] * C.rs / (4 * B_CUSP) * jnp.exp(-b * R) * cut

def cap(a, c):
    return c * jnp.tanh(a / c)

def three_body(C, P, x, S0):
    """Per-electron capped three-body terms: each electron's quadratic neighbour-sum term is capped by 2 tanh(w/2) (F-152)."""
    s0 = disp(C, x)
    tau = (s0 ** 2).sum(-1); off = C.off * cutoff(C, jnp.sqrt(tau + 1e-300))
    r3 = np.sqrt(3.)
    T = jnp.stack([r3 * (s0[..., 0] * s0[..., 1]), r3 * (s0[..., 1] * s0[..., 2]), r3 * (s0[..., 0] * s0[..., 2]),
                   (r3 / 2) * (s0[..., 0] ** 2 - s0[..., 1] ** 2), s0[..., 2] ** 2 - .5 * (s0[..., 0] ** 2 + s0[..., 1] ** 2)], -1)
    g = jnp.exp(-tau[..., None] / FW ** 2)
    Zv = jnp.einsum("ijw,wd,ijd->id", g * off[..., None], P["fv"], s0)
    Zt = jnp.einsum("ijw,wc,ijc->ic", g * off[..., None], P["ft"], T).sum(-1)
    w_i = 0.5 * ((Zv ** 2).sum(-1) + (Zt ** 2).sum(-1))
    scal = (P["f0"] + S0 @ P["fs"][C.shi]) / N
    return cap(w_i, 2.0).sum() + cap(scal + jnp.zeros(N), 2.0).sum()

def backflow(C, P, x):
    d = disp(C, x); tau = (d ** 2).sum(-1)
    cut = cutoff(C, jnp.sqrt(tau + 1e-300))
    eta = ((jnp.exp(-tau[..., None] / PW ** 2) * P["h"]).sum(-1) + P["flow"]) * cut
    return x + ((eta * C.off)[..., None] * d).sum(1)

def logU(C, P, x):
    d = disp(C, x)
    tau = (d ** 2).sum(-1)
    R = jnp.sqrt(tau + 1e-300)
    u = (jnp.exp(-tau[..., None] / PW ** 2) * P["u"]).sum(-1) * cutoff(C, R) + cusp_pair(C, P, R)
    ph = x @ C.sh.T; co, si = jnp.cos(ph), jnp.sin(ph)
    S0 = co.sum(0) ** 2 + si.sum(0) ** 2 - N
    return .5 * (u * C.off).sum() + S0 @ P["p"][C.shi] + three_body(C, P, x, S0)

def sites(C):
    # FIXED 2026-12-24: the 27 crystal sites are the primitive bcc lattice points of the 3x3x3 supercell,
    # spaced by A/3. The old code used g @ A (supercell vectors), which put all 27 orbitals on one site.
    g = np.array(list(itertools.product(range(3), repeat=3)), float)
    R = g @ (C.A / 3)
    # centre
    R = minimg_np(C, R - R.mean(0))
    return R
def minimg_np(C, d):
    f = d @ C.Ainv; return (f - np.round(f)) @ C.A

def crystal_det(C, P, y):
    R = jnp.asarray(sites(C))
    imgs = jnp.asarray(np.array(list(itertools.product((-1, 0, 1), repeat=3)), float) @ C.A)
    d = minimg(C, y[:, None] - R[None])
    dd = d[:, :, None, :] + imgs[None, None]
    alpha = jnp.exp(P["la"])
    M = jnp.sum(jnp.exp(-alpha * (dd ** 2).sum(-1)), -1)
    return jnp.linalg.slogdet(M)

def fluid_det(C, y):
    return jnp.linalg.slogdet(jnp.exp(1j * (y @ jnp.asarray(C.kocc).T)).astype(jnp.complex128))

def logpsi(C, P, x):
    y = backflow(C, P, x); U = logU(C, P, x)
    if "la" in P: s, l = crystal_det(C, P, y)
    else: s, l = fluid_det(C, y)
    return U + l + jnp.log(s.astype(jnp.complex128))

def make_local(C):
    """local(P, z flat) -> (E_loc complex uHa/e, log psi complex). Kinetic by reverse-over-reverse (no Hessian tensor)."""
    f = lambda P, z: logpsi(C, P, z.reshape(N, 3))
    vpot = C.vfun
    def one(P, z):
        lp = f(P, z)
        def grads(q):
            gr = jax.grad(lambda w: f(P, w).real)(q); gi = jax.grad(lambda w: f(P, w).imag)(q)
            return gr, gi
        (gr, gi), pull = jax.vjp(grads, z)
        n = z.shape[0]
        def body(j, acc):
            e = jnp.zeros(n).at[j].set(1.0); zz = jnp.zeros(n)
            hr = pull((e, zz))[0]; hi = pull((zz, e))[0]
            return acc[0] + hr[j], acc[1] + hi[j]
        lr, li = jax.lax.fori_loop(0, n, body, (0.0, 0.0))
        g = gr + 1j * gi
        T = -C.K * (lr + 1j * li + (g * g).sum())   # fixed 2026-12-24: C.K already holds the 1/2; the extra 0.5 halved the kinetic energy
        V = 1e6 / N * vpot(z * C.rs)
        return T + V, lp
    return one
