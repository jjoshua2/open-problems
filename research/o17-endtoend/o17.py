#!/usr/bin/env python3
"""O-17 own-code test: end-to-end training through a frozen 16-step outer
coordinate map vs native training then composing.

Scaled 2D electron gas: lengths in units of rs, box L = sqrt(pi*N),
H' = rs^2 * H = -1/2 sum_i nabla_i^2 + rs * sum_{i<j} phi(r_i-r_j),
phi = Ewald pair potential (neutralizing background) in scaled units.
Energies reported in scaled units per electron and converted to uHa/e
(E_uHa = E' / rs^2 * 1e6).

Inner state: plane-wave determinants (closed shell) at backflow coordinates
+ neural pair amplitude (neighbor-sum MLP) + pair Jastrow with 2D cusp slopes.
Outer map (frozen): z <- z + D(z)/8, 16 steps, D_i = sum_j a*exp(-(r/w)^2) d_ij
(pushes electrons apart), plus frozen outer pair amplitude at mapped coords.
Composed state: psi_theta(Phi(x)) * exp(A_out(Phi(x))). No Jacobian factor
(variational ansatz, as in the source work).
"""
import json, math, sys, time
import numpy as np
import jax
import jax.numpy as jnp
from jax import random, vmap, grad, jacfwd, jacrev

import os
jax.config.update("jax_enable_x64", os.environ.get("O17_X64","1")=="1")

# ---------------- system ----------------
N_UP = 5
N = 2 * N_UP
RS = 10.0
L = math.sqrt(math.pi * N)
SPIN = np.array([0]*N_UP + [1]*N_UP)

def kvecs(nocc):
    ks = []
    R = 4
    cand = [(nx, ny) for nx in range(-R, R+1) for ny in range(-R, R+1)]
    cand.sort(key=lambda t: (t[0]**2 + t[1]**2, t))
    ks = cand[:nocc]
    return np.array(ks, dtype=np.float64) * (2*math.pi/L)

K = jnp.array(kvecs(N_UP))          # (nocc,2)
WIDTHS = jnp.array([0.25, 0.5, 0.9, 1.5])
NW = len(WIDTHS)

# frozen outer map / amplitude (set by pilot, then frozen)
MAP_A = 0.055
MAP_W = 0.75
OUT_C = -0.35
OUT_W = 0.65
MAP_STEPS = 16

# ---------------- geometry helpers ----------------
def min_image(d):
    return d - L * jnp.round(d / L)

def pair_disp(x):
    """d[i,j] = min-image x_i - x_j, r[i,j]. x:(N,2)"""
    d = min_image(x[:, None, :] - x[None, :, :])
    r = jnp.sqrt(jnp.sum(d*d, axis=-1) + 1e-12)
    return d, r

# ---------------- Ewald potential ----------------
ALPHA = 0.45   # Ewald splitting (scaled units)
def _ewald_tables(alpha, nmax=2, gmax=5):
    ns = [(i, j) for i in range(-nmax, nmax+1) for j in range(-nmax, nmax+1)]
    gs = [(i, j) for i in range(-gmax, gmax+1) for j in range(-gmax, gmax+1) if (i, j) != (0, 0)]
    return (np.array(ns, dtype=np.float64) * L,
            np.array(gs, dtype=np.float64) * (2*math.pi/L))

_NS, _GS = _ewald_tables(ALPHA)
NS_T = jnp.array(_NS); GS_T = jnp.array(_GS)
G2 = jnp.sum(GS_T**2, axis=1)
GCOEF = (2*math.pi/(L*L)) * jax.scipy.special.erfc(jnp.sqrt(G2)/(2*ALPHA)) / jnp.sqrt(G2)

def phi_pair(dvec):
    """Ewald pair potential for one displacement (min-image not assumed)."""
    # real space: sum_n erfc(alpha|r+nL|)/|r+nL|, exclude singular self handled by caller pairs i!=j
    rr = dvec[None, :] + NS_T                       # (nimg,2)
    rn = jnp.sqrt(jnp.sum(rr*rr, axis=1) + 1e-300)
    real = jnp.sum(jax.scipy.special.erfc(ALPHA*rn) / rn)
    recip = jnp.sum(GCOEF * jnp.cos(GS_T @ dvec))
    const = -math.pi/(L*L*ALPHA**2) - 2*ALPHA/math.sqrt(math.pi)
    return real + recip + const

def potential(x):
    d, r = pair_disp(x)
    # sum over i<j of phi(d_ij); phi periodic so min-image d is fine
    vals = vmap(vmap(phi_pair))(d)                  # (N,N)
    iu = jnp.triu_indices(N, 1)
    return jnp.sum(vals[iu])

# ---------------- parameters ----------------
def init_params(key):
    k1, k2, k3, k4 = random.split(key, 4)
    H = 16
    return {
        # pair amplitude coefs [spin_channel(0=same,1=opp), width]
        "pair": 0.05 * random.normal(k1, (2, NW)),
        # backflow coefs [spin_channel, width]
        "bf": 0.02 * random.normal(k2, (2, NW)),
        # neighbor-sum MLP: input 2*NW (same/opp sums per width)
        "W1": 0.3 * random.normal(k3, (2*NW, H)) / math.sqrt(2*NW),
        "b1": jnp.zeros(H),
        "W2": 0.1 * random.normal(k4, (H,)),
        # trainable Jastrow scale multipliers (opp, same)
        "jas": jnp.array([1.0, 1.0]),
    }

def flatten(p):
    leaves, treedef = jax.tree_util.tree_flatten(p)
    shapes = [x.shape for x in leaves]
    sizes = [int(np.prod(s)) for s in shapes]
    return jnp.concatenate([x.ravel() for x in leaves]), (treedef, tuple(shapes), tuple(sizes))

def unflatten(vec, meta):
    treedef, shapes, sizes = meta
    leaves, i = [], 0
    for s, n in zip(shapes, sizes):
        leaves.append(vec[i:i+n].reshape(s)); i += n
    return jax.tree_util.tree_unflatten(treedef, leaves)

# ---------------- wavefunction ----------------
SAME = jnp.array((SPIN[:, None] == SPIN[None, :]).astype(np.float64))
EYE = jnp.eye(N)

def inner_logpsi(p, y):
    """log|psi| and sign of inner state at coordinates y (N,2)."""
    d, r = pair_disp(y)
    feats = jnp.exp(-(r[:, :, None]/WIDTHS[None, None, :])**2) * (1-EYE)[:, :, None]
    same_f = feats * SAME[:, :, None]
    opp_f = feats * (1-SAME)[:, :, None]
    # neural pair amplitude
    amp = jnp.sum(p["pair"][0][None, None, :] * same_f + p["pair"][1][None, None, :] * opp_f)
    # neighbor-sum MLP amplitude
    h_in = jnp.concatenate([jnp.sum(same_f, axis=1), jnp.sum(opp_f, axis=1)], axis=1)  # (N,2NW)
    hid = jnp.tanh(h_in @ p["W1"] + p["b1"])
    amp = amp + jnp.sum(hid @ p["W2"])
    # Jastrow with 2D cusp slopes (scaled: opp RS*1, same RS/4), short-range form
    rc = 0.18
    cusp = (RS * jnp.exp(-r/rc) * r) * (1-EYE)
    jas = 0.5 * jnp.sum(cusp * (p["jas"][1]*(1-SAME) + 0.25*p["jas"][0]*SAME))
    # backflow coordinates
    eta = jnp.sum((p["bf"][0][None, None, :]*same_f + p["bf"][1][None, None, :]*opp_f), axis=2)
    bf = jnp.sum(eta[:, :, None] * d, axis=1)                       # (N,2)
    bfn = jnp.sqrt(jnp.sum(bf*bf, axis=1, keepdims=True) + 1e-12)
    cap = 0.45
    bf = bf * (cap*jnp.tanh(bfn/cap)/bfn)
    ybf = y + bf
    # determinants
    def logdet(rows):
        M = jnp.exp(1j * (ybf[rows] @ K.T))                        # (nocc,nocc)
        sign, logabs = jnp.linalg.slogdet(M)
        return logabs, sign
    la_up, s_up = logdet(jnp.arange(N_UP))
    la_dn, s_dn = logdet(jnp.arange(N_UP, N))
    logabs = la_up + la_dn + amp + jas
    sign = s_up * s_dn
    return logabs, sign

def outer_map(x, map_a):
    def step(z, _):
        d, r = pair_disp(z)
        w = map_a * jnp.exp(-(r/MAP_W)**2) * (1-EYE)
        Dz = jnp.sum(w[:, :, None] * d, axis=1)
        return z + Dz/8.0, None
    z, _ = jax.lax.scan(step, x, None, length=MAP_STEPS)
    return z

def outer_amp(z, out_c):
    d, r = pair_disp(z)
    return 0.5 * out_c * jnp.sum(jnp.exp(-(r/OUT_W)**2) * (1-EYE))

def logpsi(p, x, composed, map_a=MAP_A, out_c=OUT_C):
    if composed:
        z = outer_map(x, map_a)
        la, s = inner_logpsi(p, z)
        return la + outer_amp(z, out_c), s
    return inner_logpsi(p, x)

# local energy: E = -1/2 [ lap logpsi + |grad logpsi|^2 ] + RS*V
# (sign is locally constant a.e.; grad of log|psi| is what enters)
def local_energy(p, x, composed, map_a=MAP_A, out_c=OUT_C):
    f = lambda xx: logpsi(p, xx, composed, map_a, out_c)[0]
    g = grad(f)(x)
    lap = jnp.trace(jacfwd(grad(f))(x).reshape(N*2, N*2))
    return -0.5*(lap + jnp.sum(g*g)) + RS * potential(x)

def _logpsi_batch(p, xs, composed, map_a, out_c):
    return vmap(lambda x: logpsi(p, x, composed, map_a, out_c)[0])(xs)

def _eloc_batch(p, xs, composed, map_a, out_c):
    return vmap(lambda x: local_energy(p, x, composed, map_a, out_c))(xs)

_logpsi_jit = {c: jax.jit(lambda p, xs, a, oc, c=c: _logpsi_batch(p, xs, c, a, oc)) for c in (False, True)}
_eloc_jit = {c: jax.jit(lambda p, xs, a, oc, c=c: _eloc_batch(p, xs, c, a, oc)) for c in (False, True)}

def logpsi_batch(p, xs, composed, map_a=MAP_A, out_c=OUT_C):
    return _logpsi_jit[composed](p, xs, map_a, out_c)

def eloc_batch(p, xs, composed, map_a=MAP_A, out_c=OUT_C):
    return _eloc_jit[composed](p, xs, map_a, out_c)

# ---------------- MCMC ----------------
def _mcmc_scan(p, xs, key, composed, sigma, sweeps, map_a, out_c):
    lp = _logpsi_batch(p, xs, composed, map_a, out_c)
    def step(carry, _):
        xs, lp, key = carry
        key, k1, k2 = random.split(key, 3)
        prop = jnp.mod(xs + sigma * random.normal(k1, xs.shape), L)
        lp_prop = _logpsi_batch(p, prop, composed, map_a, out_c)
        logu = jnp.log(random.uniform(k2, (xs.shape[0],)))
        accept = (2*(lp_prop - lp) > logu)
        xs = jnp.where(accept[:, None, None], prop, xs)
        lp = jnp.where(accept, lp_prop, lp)
        return (xs, lp, key), (xs, jnp.mean(accept))
    (xs, lp, key), (traj, accs) = jax.lax.scan(step, (xs, lp, key), None, length=sweeps)
    return xs, traj, jnp.mean(accs)

_mcmc_jit = {c: jax.jit(lambda p, xs, key, sigma, sweeps, a, oc, c=c:
                        _mcmc_scan(p, xs, key, c, sigma, sweeps, a, oc),
                        static_argnums=4) for c in (False, True)}

def mcmc(p, xs, key, composed, sigma, sweeps, collect_from=0, map_a=MAP_A, out_c=OUT_C):
    xs, traj, acc = _mcmc_jit[composed](p, xs, key, sigma, sweeps, map_a, out_c)
    coll = traj[collect_from:] if collect_from < sweeps else xs[None]
    return xs, coll, float(acc)

def adapt_sigma(p, xs, key, composed, sigma=0.35, rounds=8, map_a=MAP_A, out_c=OUT_C):
    for _ in range(rounds):
        key, k = random.split(key)
        xs, _, acc = mcmc(p, xs, k, composed, sigma, sweeps=15, map_a=map_a, out_c=out_c)
        if acc > 0.55: sigma *= 1.25
        elif acc < 0.35: sigma /= 1.25
    return xs, sigma

_score_cache = {}
def _score_jit_fn(composed):
    if composed not in _score_cache:
        def f(vec, xs, meta, map_a, out_c):
            return jacrev(lambda vv: _logpsi_batch(unflatten(vv, meta), xs, composed, map_a, out_c))(vec)
        _score_cache[composed] = jax.jit(f, static_argnums=2)
    return _score_cache[composed]
class _ScoreJit:
    def __getitem__(self, composed): return _score_jit_fn(composed)
_score_jit = _ScoreJit()

# ---------------- training ----------------
def train(p0, key, composed, steps=250, walkers=160, lr=0.012, sigma0=0.35, map_a=MAP_A, out_c=OUT_C, subset=64):
    key, kinit, k = random.split(key, 3)
    xs = L * random.uniform(kinit, (walkers, N, 2))
    xs, sigma = adapt_sigma(p0, xs, k, composed, sigma0, map_a=map_a, out_c=out_c)
    vec, meta = flatten(p0)
    m = jnp.zeros_like(vec); v = jnp.zeros_like(vec)
    hist = []
    for step in range(steps):
        key, k = random.split(key)
        p = unflatten(vec, meta)
        xs, _, acc = mcmc(p, xs, k, composed, sigma, sweeps=4, map_a=map_a, out_c=out_c)
        el = eloc_batch(p, xs[:subset], composed, map_a, out_c)
        # score-function gradient: 2 Cov(E_loc, d log|psi|/d theta)
        G = _score_jit[composed](vec, xs[:subset], meta, map_a, out_c)    # (subset, npar)
        el_c = el - jnp.mean(el)
        # clip local-energy outliers for gradient stability (disclosed)
        sd = jnp.std(el) + 1e-12
        el_c = jnp.clip(el_c, -6*sd, 6*sd)
        g = 2.0 * jnp.mean(el_c[:, None] * (G - jnp.mean(G, axis=0)), axis=0)
        g = jnp.clip(g, -5.0, 5.0)
        lr_t = lr * (0.35 + 0.65*0.5*(1+math.cos(math.pi*step/steps)))
        m = 0.9*m + 0.1*g; v = 0.999*v + 0.001*g*g
        mh = m/(1-0.9**(step+1)); vh = v/(1-0.999**(step+1))
        vec = vec - lr_t * mh/(jnp.sqrt(vh)+1e-8)
        if step % 50 == 0 or step == steps-1:
            hist.append((step, float(jnp.mean(el))/N, float(jnp.std(el))/math.sqrt(subset)/N, acc))
    return unflatten(vec, meta), hist, sigma

def evaluate(p, key, composed, walkers=256, burn=60, sweeps=200, sigma0=0.35, x0=None, map_a=MAP_A, out_c=OUT_C, nblocks=20, eloc_walkers=128):
    key, kinit, k = random.split(key, 3)
    xs = L*random.uniform(kinit, (walkers, N, 2)) if x0 is None else x0
    xs, sigma = adapt_sigma(p, xs, k, composed, sigma0, map_a=map_a, out_c=out_c)
    key, k = random.split(key)
    xs, _, _ = mcmc(p, xs, k, composed, sigma, sweeps=burn, map_a=map_a, out_c=out_c)
    key, k = random.split(key)
    # collect in blocks of 25 sweeps, eloc on final config of each block-step subset
    block_means = []
    per = sweeps//nblocks
    for b in range(nblocks):
        key, k = random.split(key)
        xs, coll, acc = mcmc(p, xs, k, composed, sigma, sweeps=per, collect_from=0, map_a=map_a, out_c=out_c)
        # eloc on every 5th collected sweep to limit cost, all walkers
        sub = coll[::10, :eloc_walkers].reshape(-1, N, 2)
        el = eloc_batch(p, sub, composed, map_a, out_c)
        block_means.append(float(jnp.mean(el))/N)
    bm = np.array(block_means)
    return float(np.mean(bm)), float(np.std(bm, ddof=1)/math.sqrt(nblocks)), sigma

# ---------------- checks ----------------
def fd_check(seed=0):
    key = random.PRNGKey(seed)
    p = init_params(key)
    vec, meta = flatten(p)
    rng = np.random.default_rng(seed)
    xs = jnp.array(L*rng.random((24, N, 2)))
    direction = jnp.array(rng.normal(size=vec.shape)); direction = direction/jnp.linalg.norm(direction)
    for composed in (False, True):
        f = lambda vv: jnp.mean(logpsi_batch(unflatten(vv, meta), xs, composed))
        ad = float(grad(f)(vec) @ direction)
        eps = 1e-5
        fd = float((f(vec+eps*direction) - f(vec-eps*direction))/(2*eps))
        print(f"FD logpsi composed={composed}: autodiff={ad:.8f} fd={fd:.8f} relerr={abs(ad-fd)/max(abs(fd),1e-12):.2e}")
        fe = lambda vv: jnp.mean(eloc_batch(unflatten(vv, meta), xs[:8], composed))
        ad_e = float(grad(fe)(vec) @ direction)
        fd_e = float((fe(vec+eps*direction) - fe(vec-eps*direction))/(2*eps))
        print(f"FD eloc   composed={composed}: autodiff={ad_e:.8f} fd={fd_e:.8f} relerr={abs(ad_e-fd_e)/max(abs(fd_e),1e-12):.2e}")

def ewald_check():
    # alpha-independence: phi_alpha1 - phi_alpha2 should be ~constant in r
    global ALPHA, NS_T, GS_T, GCOEF
    rng = np.random.default_rng(1)
    ds = [np.array([x, 0.3]) for x in (0.4, 0.9, 1.7, 2.6)]
    vals = {}
    for alpha in (0.35, 0.55, 0.8):
        ALPHA = alpha
        ns, gs = _ewald_tables(alpha)
        NS_T = jnp.array(ns); GS_T = jnp.array(gs)
        g2 = jnp.sum(GS_T**2, axis=1)
        GCOEF = (2*math.pi/(L*L)) * jax.scipy.special.erfc(jnp.sqrt(g2)/(2*alpha)) / jnp.sqrt(g2)
        vals[alpha] = [float(phi_pair(jnp.array(d))) for d in ds]
    print("Ewald phi by alpha:", {k: [round(x, 6) for x in v] for k, v in vals.items()})
    base = np.array(vals[0.35])
    for a in (0.55, 0.8):
        diff = np.array(vals[a]) - base
        print(f"alpha {a} - 0.35 diffs: {np.round(diff,6)} spread={diff.max()-diff.min():.2e}")

def pilot():
    t0 = time.time()
    for seed in (101,):
        p = init_params(random.PRNGKey(seed))
        e_nat, se_nat, _ = evaluate(p, random.PRNGKey(seed+1), False, walkers=256, burn=60, sweeps=200)
        print(f"seed {seed} native untrained E/e={e_nat:.5f} +- {se_nat:.5f}  ({time.time()-t0:.0f}s)", flush=True)
        for a, c in [(0.0,0.0),(0.03,0.0),(0.055,0.0),(0.09,0.0),(0.0,-0.35),(0.03,-0.35),(0.055,-0.2),(0.055,-0.35),(0.055,-0.6),(0.09,-0.35)]:
                e, se, _ = evaluate(p, random.PRNGKey(seed+2), True, walkers=256, burn=60, sweeps=200, map_a=a, out_c=c)
                print(f"seed {seed} MAP_A={a} OUT_C={c} composed E/e={e:.5f} +- {se:.5f} gain_vs_native={e_nat-e:+.5f} ({time.time()-t0:.0f}s)", flush=True)

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    if mode == "check":
        ewald_check()
        fd_check()
    elif mode == "pilot":
        pilot()
