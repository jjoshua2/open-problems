"""Direct VMC of psi_theta = psi_0 exp(theta.F) (cusp-preserving spin pair-factor correction), with checkpointing.
Starts B chains from bank configurations of the base state, burns in, then records local energy, <S^2> (all up-down swaps),
and crowding diagnostics (nearest-neighbour distances, fraction of electrons in the densest disc) every thin sweeps.
theta from a con_*.json key (--which Emin|S2min|Es2zero) or zero (--which base)."""
import sys, os, time, json, numpy as np, jax, jax.numpy as jnp, core, feats as FT
from eloc import make_eloc
name = sys.argv[1]; kw = dict(a.split('=') for a in sys.argv[2:])
which = kw.get('which', 'base'); B = int(kw.get('B', 32)); burn = int(kw.get('burn', 300)); keep = int(kw.get('keep', 40))
thin = int(kw.get('thin', 10)); seed = int(kw.get('seed', 3)); s2every = int(kw.get('s2every', 1)); tag = kw.get('tag', which)
outdir = kw.get('outdir', '../out/vmc'); os.makedirs(outdir, exist_ok=True)
ck = f'{outdir}/{name}_{tag}.ckpt.npz'; out = f'{outdir}/{name}_{tag}.npz'
inst, f, par = core.load(name); n = inst['n_sites']; m = n // 2; rs = float(inst['params']['rs']); L = np.sqrt(np.pi * n) * rs
if which == 'base': theta = np.zeros(12)
else: theta = np.array(json.load(open(kw.get('con', f'../out/con_{name}.json')))[which]['theta'])
feats, fnames = FT.make_feats(n, rs)
th = jnp.asarray(theta)
def lp(x):  # x (B, n*2) in units rs
    xx = x * rs
    return f(par, xx.reshape(x.shape[0], -1))[1] + jax.vmap(feats)(xx.reshape(x.shape[0], -1)) @ th
def lp1(x):
    s, l = f(par, x[None]); return s[0], l[0] + feats(x) @ th
el = make_eloc(lambda p, x: (None, jax.vmap(lambda y: lp1(y)[1])(x)), par, inst)
I, J = [a.ravel() for a in np.meshgrid(np.arange(m), np.arange(m, n), indexing='ij')]
def s2one(x):  # x flat bohr
    xr = x.reshape(n, 2)  # particle-indexed swaps (x is flat, length n*2)
    y = jnp.repeat(xr[None], len(I), 0); r = jnp.arange(len(I))
    y = y.at[r, I].set(xr[J]).at[r, J].set(xr[I])
    s0, l0 = lp1(x); s, l = jax.vmap(lambda yy: lp1(yy.reshape(-1)))(y)
    return m - jnp.sum(s * s0 * jnp.exp(l - l0))
s2f = jax.jit(s2one)
@jax.jit
def run(x, l, key, step, nstep):
    def body(i, c):
        x, l, key, am, nm, asw, ns = c
        key, a, b, e, g, h = jax.random.split(key, 6)
        sw = jax.random.uniform(a, (x.shape[0],)) < .35
        y1 = x + step * jax.random.normal(b, x.shape)
        ii = jax.random.randint(e, (x.shape[0],), 0, m); jj = m + jax.random.randint(g, (x.shape[0],), 0, m)
        r = jnp.arange(x.shape[0]); y2 = x.at[r, ii].set(x[r, jj]).at[r, jj].set(x[r, ii])
        y = jnp.where(sw[:, None, None], y2, y1); ln = lp(y); ln = jnp.where(jnp.isnan(ln), -jnp.inf, ln)
        ok = jnp.log(jax.random.uniform(h, (x.shape[0],))) < 2 * (ln - l)
        x = jnp.where(ok[:, None, None], y, x); l = jnp.where(ok, ln, l)
        return x, l, key, am + (ok & ~sw), nm + ~sw, asw + (ok & sw), ns + sw
    z = jnp.zeros(x.shape[0])
    x, l, key, am, nm, asw, ns = jax.lax.fori_loop(0, nstep, body, (x, l, key, z, z, z, z))
    return x, l, key, am / jnp.maximum(nm, 1), asw.sum() / jnp.maximum(ns.sum(), 1)
lpb = jax.jit(lp)

def crowd(xr):  # xr (n,2) in rs units
    d = xr[:, None] - xr[None]; Lc = np.sqrt(np.pi * n); d -= Lc * np.round(d / Lc); dist = np.sqrt((d ** 2).sum(-1)) * rs
    np.fill_diagonal(dist, np.inf)
    nn = dist.min(1)
    # max number of electrons within radius 1.5 rs of any electron
    cnt = (dist < 1.5 * rs).sum(1) + 1
    return nn.min() / rs, np.median(nn) / rs, cnt.max()

if os.path.exists(ck):
    z = np.load(ck); x = jnp.asarray(z['x']); l = jnp.asarray(z['l']); key = jax.random.wrap_key_data(jnp.asarray(z['key'])); step = jnp.asarray(z['step'])
    kb = int(z['kb']); kept = int(z['kept']); rec = {k: (list(z[k][:kept]) if k in z.files else []) for k in ['E', 'S2', 'crowd', 'K', 'V']}
    print('resume kb', kb, 'kept', kept, flush=True)
else:
    zb = np.load(kw.get('bank', f'../banks/{name}.npz')); Xb = zb['x'].astype(float)
    allc = Xb.reshape(-1, n, 2); rg = np.random.default_rng(seed)
    x = jnp.asarray(allc[rg.choice(len(allc), B, replace=False)]); l = lpb(x); key = jax.random.key(seed + 1)
    step = jnp.asarray(0.1); kb = 0; kept = 0; rec = {'E': [], 'S2': [], 'crowd': [], 'K': [], 'V': []}
nb = 10
t0 = time.time()
def save():
    np.savez(ck + '.tmp.npz', x=np.asarray(x), l=np.asarray(l), key=np.asarray(jax.random.key_data(key)), step=np.asarray(step), kb=kb, kept=kept,
             E=np.array(rec['E']).reshape(kept, B), S2=np.array(rec['S2']).reshape(kept, B), crowd=np.array(rec['crowd']).reshape(kept, B, 3),
             K=np.array(rec['K']).reshape(-1, B), V=np.array(rec['V']).reshape(-1, B))
    os.replace(ck + '.tmp.npz', ck)
while kb < nb:
    x, l, key, a, s = run(x, l, key, step, burn // nb)
    step = jnp.clip(jnp.mean(step) * jnp.exp(0.7 * (a.mean() - .3)), 1e-3, 1.); kb += 1; save()
    print(f'burn {kb}/{nb} acc {float(a.mean()):.2f} step {float(step):.4f} t={time.time() - t0:.0f}s', flush=True)
while kept < keep:
    x, l, key, a, s = run(x, l, key, step, thin)
    xf = np.asarray(x) * rs
    EV = [el(jnp.asarray(xx.reshape(-1))) for xx in xf]
    E = [float(e[0]) for e in EV]; rec['K'].append([float(e[1]) for e in EV]); rec['V'].append([float(e[2]) for e in EV])
    S2 = [float(s2f(jnp.asarray(xx.reshape(-1)))) if kept % s2every == 0 else np.nan for xx in xf]
    Cr = [crowd(np.asarray(xx)) for xx in np.asarray(x)]
    rec['E'].append(E); rec['S2'].append(S2); rec['crowd'].append(Cr); kept += 1; save()
    Ea = np.array(rec['E'])
    print(f'keep {kept}/{keep} E/e {Ea.mean() / n * 1e6:.1f} uHa  S2 {np.nanmean(rec["S2"]):.3f} acc {float(a.mean()):.2f} t={time.time() - t0:.0f}s', flush=True)
np.savez_compressed(out, E=np.array(rec['E']), S2=np.array(rec['S2']), crowd=np.array(rec['crowd']), K=np.array(rec['K']), V=np.array(rec['V']), theta=theta, x=np.asarray(x))
print('saved', out, flush=True)
