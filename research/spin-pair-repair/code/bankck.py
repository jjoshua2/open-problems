"""Checkpointed version of bank.py: samples |psi|^2 with core.sample's kernel in blocks, saving positions, log|psi|,
RNG key and step size after every block so a killed run resumes. Same moves as core.sample (positions + up-down swaps)."""
import sys, os, time, numpy as np, jax, jax.numpy as jnp, core
name = sys.argv[1]; kw = dict(a.split('=') for a in sys.argv[2:])
tag = kw.get('tag', '_small'); B = int(kw.get('B', 32)); burn = int(kw.get('burn', 400)); keep = int(kw.get('keep', 16))
thin = int(kw.get('thin', 25)); seed = int(kw.get('seed', 7)); blk = int(kw.get('blk', 50))
out = f'../banks/{name}{tag}.npz'; ck = f'../banks/{name}{tag}.ckpt.npz'
inst, f, par = core.load(name); n = inst['n_sites']; nu = inst['params']['N_up']; nd = n - nu; rs = float(inst['params']['rs'])
C = core.cell(inst); rng = np.random.default_rng(seed)
lp = lambda x: f(par, (x * rs).reshape(x.shape[0], -1))[1]
@jax.jit
def run(x, l, key, step, nstep):
    def body(i, c):
        x, l, key, am, nm, asw, ns = c
        key, a, b, e, g, h = jax.random.split(key, 6)
        sw = (jax.random.uniform(a, (x.shape[0],)) < .35) & (nd > 0)
        y1 = x + step[:, None, None] * jax.random.normal(b, x.shape)
        ii = jax.random.randint(e, (x.shape[0],), 0, nu); jj = nu + jax.random.randint(g, (x.shape[0],), 0, max(nd, 1))
        r = jnp.arange(x.shape[0]); y2 = x.at[r, ii].set(x[r, jj]).at[r, jj].set(x[r, ii]) if nd > 0 else x
        y = jnp.where(sw[:, None, None], y2, y1); ln = lp(y); ln = jnp.where(jnp.isnan(ln), -jnp.inf, ln)
        ok = jnp.log(jax.random.uniform(h, (x.shape[0],))) < 2 * (ln - l)
        x = jnp.where(ok[:, None, None], y, x); l = jnp.where(ok, ln, l)
        return x, l, key, am + (ok & ~sw), nm + ~sw, asw + (ok & sw), ns + sw
    z = jnp.zeros(x.shape[0])
    x, l, key, am, nm, asw, ns = jax.lax.fori_loop(0, nstep, body, (x, l, key, z, z, z, z))
    return x, l, key, am / jnp.maximum(nm, 1), asw.sum() / jnp.maximum(ns.sum(), 1)

nb = 30; burn_blocks = [(k + 1) * burn // nb - k * burn // nb for k in range(nb)]
if os.path.exists(ck):
    z = np.load(ck); x = jnp.asarray(z['x']); l = jnp.asarray(z['l']); key = jax.random.wrap_key_data(jnp.asarray(z['key'])); step = jnp.asarray(z['step'])
    kb = int(z['kb']); kept = int(z['kept']); X = list(z['X'][:kept]); Ls = list(z['Ls'][:kept])
    print('resume kb', kb, 'kept', kept, flush=True)
else:
    x = np.concatenate([core.start(inst, B // 2, rng, True), core.start(inst, B - B // 2, rng, False)])
    x = jnp.asarray(x); l = lp(x); key = jax.random.key(seed + 1); step = jnp.full(B, .3 / np.sqrt(n)); kb = 0; kept = 0; X = []; Ls = []
t0 = time.time()
def save():
    Xs = np.stack(X, 1) if X else np.zeros((B, 0, n, 2)); Lss = np.stack(Ls, 1) if Ls else np.zeros((B, 0))
    np.savez(ck + '.tmp.npz', x=np.asarray(x), l=np.asarray(l), key=np.asarray(jax.random.key_data(key)), step=np.asarray(step), kb=kb, kept=kept, X=Xs, Ls=Lss)
    os.replace(ck + '.tmp.npz', ck)
while kb < nb:
    done_in = 0
    # burn block kb may be split into chunks of blk
    total = burn_blocks[kb]
    x, l, key, a, s = run(x, l, key, step, total); step = jnp.clip(step * jnp.exp(1. * (a - .3)), 1e-3, 1.)
    kb += 1; save(); print(f'burn block {kb}/{nb} t={time.time() - t0:.0f}s', flush=True)
step = jnp.full(B, jnp.median(step))
while kept < keep:
    left = thin
    while left > 0:
        k = min(blk, left); x, l, key, a, s = run(x, l, key, step, k); left -= k
        if left > 0: save_partial = (np.asarray(x), np.asarray(l), np.asarray(key))
    X.append(np.asarray(x)); Ls.append(np.asarray(l)); kept += 1; save()
    print(f'keep {kept}/{keep} t={time.time() - t0:.0f}s', flush=True)
np.savez_compressed(out, x=np.stack(X, 1).astype(np.float32), l=np.stack(Ls, 1))
print('saved', np.stack(X, 1).shape, flush=True)
