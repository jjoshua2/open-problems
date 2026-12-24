#!/usr/bin/env python3
"""O-47: direct Metropolis sampling of |psi_shape|^2 (frozen ten-term refit, square 26e rs50), bohr coordinates.

proposal families (--family):
  all    : all-electron Gaussian random-walk MH (original ADJUST style), + up/down swap every 4 steps
  single : one-electron (2 coordinates) Gaussian random-walk MH, 26 attempts = one sweep, + swap every 4 sweeps
  mala   : all-electron MALA (Langevin drift with grad log|psi|^2) MH, + swap every 4 steps
start (--start): uniform (uniform box) or compressed (fractional coords .5 + .14 (u-.5), original ADJUST compressed start)
Checkpointed: completed blocks, partial block, walkers, log|psi|, step, RNG state, iteration count.
"""
import os, sys, json, time, argparse, resource
try:
    open('/proc/self/oom_score_adj', 'w').write('1000')
except Exception:
    pass
HERE = os.path.dirname(os.path.abspath(__file__))
SD = os.path.join(HERE, 'research/heg2d-rs50/neural/HEG2D-size')
BB = os.path.join(HERE, 'research/heg2d-rs50/neural/')
os.chdir(SD)
sys.path[:0] = [SD, BB, BB+'HEG2D-tangent', BB+'HEG2D-mixed', BB+'HEG2D-response', BB+'HEG2D-repair', BB+'HEG2D-hierarchy', BB+'HEG2D-density', BB+'HEG2D-transfer', BB+'HEG2D-expansion', BB+'HEG2D-balance/balance']
import numpy as np
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import adjust_state as AS

def atomic_savez(path, **kw):
    tmp = path + '.tmp.npz'; np.savez(tmp, **kw); os.replace(tmp, path)

def atomic_json(path, obj):
    tmp = path + '.tmp'; json.dump(obj, open(tmp, 'w'), indent=1); os.replace(tmp, path)

def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6

N = 26
RS = 50
L = np.sqrt(N * np.pi) * RS

def diagnostics(x):
    r = (np.asarray(x) % L).reshape(-1, N, 2)
    out = {}
    z = np.exp(2j * np.pi * r / L).mean(1)
    out['m2'] = (np.abs(z) ** 2).mean(1)
    ang = np.angle(z)
    d = r / L - ang[:, None, :] / (2 * np.pi); d -= np.round(d)
    out['rg'] = np.sqrt((d ** 2).sum(-1).mean(1))
    dd = r[:, :, None] - r[:, None]; dd -= L * np.round(dd / L); dist = np.sqrt((dd ** 2).sum(-1))
    dist[:, np.arange(N), np.arange(N)] = np.inf
    out['mind'] = dist.min((1, 2)) / L
    # crowding: neighbours within 0.15 L and 0.25 L of each electron (both spins)
    out['nb015'] = ((dist < 0.15 * L)).sum((1, 2)) / N
    out['nb025'] = ((dist < 0.25 * L)).sum((1, 2)) / N
    # largest cluster via union at 0.2 L (number of electrons in biggest connected cluster)
    adj = dist < 0.2 * L
    big = []
    for a in adj:
        lab = -np.ones(N, int); c = 0
        for i in range(N):
            if lab[i] >= 0: continue
            stack = [i]; lab[i] = c
            while stack:
                u = stack.pop()
                for v in np.flatnonzero(a[u]):
                    if lab[v] < 0:
                        lab[v] = c; stack.append(v)
            c += 1
        big.append(np.bincount(lab).max())
    out['cluster'] = np.array(big, float)
    # spread about the box: mean distance to centroid in fractional coords (not periodic) -- skip
    return out

def make_start(kind, chains, rng):
    z = rng.random((chains, N, 2))
    if kind == 'compressed':
        z = .5 + .14 * (z - .5)
    elif kind != 'uniform':
        raise ValueError(kind)
    return (z * L).reshape(chains, 2 * N)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--family', required=True, choices=['all', 'single', 'mala'])
    ap.add_argument('--start', required=True, choices=['uniform', 'compressed'])
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--chains', type=int, default=8)
    ap.add_argument('--steps-per-record', type=int, default=4)
    ap.add_argument('--records-per-block', type=int, default=10)
    ap.add_argument('--blocks', type=int, default=40)
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--step', type=float, default=None)
    ap.add_argument('--adapt-blocks', type=int, default=4)
    ap.add_argument('--target-acc', type=float, default=None)
    ap.add_argument('--key', default='shape')
    ap.add_argument('--max-wall-s', type=float, default=2600.0)
    a = ap.parse_args()
    if not os.path.isabs(a.outdir): a.outdir = os.path.join(HERE, a.outdir)
    t0 = time.time()
    os.makedirs(a.outdir, exist_ok=True)
    m = AS.model(False, RS, a.key)
    lpb = jax.jit(lambda x: m(x % L)[1])
    C = a.chains

    @jax.jit
    def step_all(x, lp, h, noise, logu):
        y = (x + h * noise) % L
        ly = lpb(y)
        ok = logu < 2 * (ly - lp)
        return jnp.where(ok[:, None], y, x), jnp.where(ok, ly, lp), ok.sum()

    @jax.jit
    def step_single(x, lp, h, noise, logu, idx):
        # idx: (C,) electron index per chain; noise (C,2)
        def one(c, carry):
            return carry
        ar = jnp.arange(C)
        cols0 = 2 * idx
        y = x
        y = y.at[ar, cols0].set((x[ar, cols0] + h * noise[:, 0]) % L)
        y = y.at[ar, cols0 + 1].set((x[ar, cols0 + 1] + h * noise[:, 1]) % L)
        ly = lpb(y)
        ok = logu < 2 * (ly - lp)
        return jnp.where(ok[:, None], y, x), jnp.where(ok, ly, lp), ok.sum()

    grad1 = jax.grad(lambda z: m(z[None] % L)[1][0])
    gradb = jax.jit(jax.vmap(grad1))

    @jax.jit
    def step_mala(x, lp, h, noise, logu):
        g = 2.0 * gradb(x)  # grad of log target
        y = (x + 0.5 * h * h * g + h * noise) % L
        ly = lpb(y)
        gy = 2.0 * gradb(y)
        # log q(y->x) - log q(x->y)
        dx = (x - y + 0.5 * L) % L - 0.5 * L
        # log q(x|y) - log q(y|x); proposal mean is +0.5 h^2 grad, so the offsets carry +.
        # (The first launch of the mala family on 2026-12-23 used '-' here, which breaks detailed balance; see mala_check.py.)
        fwd = dx + 0.5 * h * h * g
        bwd = -dx + 0.5 * h * h * gy
        lq = -(bwd ** 2).sum(1) / (2 * h * h) + (fwd ** 2).sum(1) / (2 * h * h)
        ok = logu < 2 * (ly - lp) + lq
        ok = ok & jnp.isfinite(ly)
        return jnp.where(ok[:, None], y, x), jnp.where(ok, ly, lp), ok.sum()

    @jax.jit
    def swap(x, lp, j, k, logu):
        y = x.reshape(C, N, 2)
        yj = y[jnp.arange(C), j]; yk = y[jnp.arange(C), k]
        y = y.at[jnp.arange(C), j].set(yk).at[jnp.arange(C), k].set(yj)
        y = y.reshape(C, 2 * N)
        ly = lpb(y)
        ok = logu < 2 * (ly - lp)
        return jnp.where(ok[:, None], y, x), jnp.where(ok, ly, lp), ok.sum()

    default_step = {'all': 0.009 * L, 'single': 0.03 * L, 'mala': 0.02 * L}[a.family]
    target = a.target_acc if a.target_acc is not None else {'all': 0.35, 'single': 0.5, 'mala': 0.57}[a.family]
    sp_ = os.path.join(a.outdir, 'sampler_state.npz'); mp = os.path.join(a.outdir, 'meta.json')
    part = None
    if os.path.exists(sp_) and os.path.exists(mp):
        meta = json.load(open(mp)); stt = np.load(sp_, allow_pickle=True)
        x, lp, step = stt['x'], stt['lp'], float(stt['step'])
        rng = np.random.default_rng(); rng.bit_generator.state = stt['rng_state'].item()
        start = int(meta['completed_blocks']); iters = int(meta['iters'])
        pp_ = os.path.join(a.outdir, 'partial_block.npz')
        if os.path.exists(pp_):
            pz = np.load(pp_, allow_pickle=True)
            if int(pz['block']) == start and int(pz['nrec']) > 0:
                part = pz
                x, lp, step = pz['x_cur'], pz['lp_cur'], float(pz['step'])
                rng.bit_generator.state = pz['rng_state'].item(); iters = int(pz['iters'])
                print(f'[RESUME-PARTIAL] block {start} records done {int(pz["nrec"])}', flush=True)
        print(f'[RESUME] block {start}/{a.blocks} iters={iters}', flush=True)
    else:
        rng = np.random.default_rng(a.seed)
        x = make_start(a.start, C, rng)
        lp = np.asarray(lpb(jnp.asarray(x)))
        step = a.step if a.step is not None else default_step
        d0 = diagnostics(x)
        atomic_savez(os.path.join(a.outdir, 'start.npz'), x=x, lp=lp, **d0)
        print(f'[START] {a.family} {a.start} logpsi mean {lp.mean():.2f} min {lp.min():.2f} rg {d0["rg"].mean():.4f} step {step:.3f}', flush=True)
        iters = 0; start = 0
        atomic_savez(sp_, x=x, lp=lp, step=step, rng_state=np.array(rng.bit_generator.state, dtype=object))
        atomic_json(mp, {'family': a.family, 'start': a.start, 'seed': a.seed, 'chains': C, 'completed_blocks': 0, 'iters': 0,
                         'step': step, 'key': a.key, 'steps_per_record': a.steps_per_record,
                         'records_per_block': a.records_per_block, 'blocks': a.blocks, 'L': L, 'target_acc': target})

    def do_step(x, lp, step):
        if a.family == 'all':
            noise = rng.normal(size=(C, 2 * N)); logu = np.log(rng.uniform(size=C))
            x, lp, k = step_all(jnp.asarray(x), jnp.asarray(lp), step, jnp.asarray(noise), jnp.asarray(logu))
            acc = float(k) / C
        elif a.family == 'mala':
            noise = rng.normal(size=(C, 2 * N)); logu = np.log(rng.uniform(size=C))
            x, lp, k = step_mala(jnp.asarray(x), jnp.asarray(lp), step, jnp.asarray(noise), jnp.asarray(logu))
            acc = float(k) / C
        else:
            kk = 0
            for _ in range(N):
                idx = rng.integers(0, N, size=C)
                noise = rng.normal(size=(C, 2)); logu = np.log(rng.uniform(size=C))
                x, lp, k = step_single(jnp.asarray(x), jnp.asarray(lp), step, jnp.asarray(noise), jnp.asarray(logu), jnp.asarray(idx))
                kk += float(k)
            acc = kk / (C * N)
        return np.asarray(x), np.asarray(lp), acc

    for b in range(start, a.blocks):
        if time.time() - t0 > a.max_wall_s - 90:
            print(f'[WALL] stop before block {b}', flush=True); break
        tb = time.time(); X = []; LP = []; accs = []; sw = []; ri0 = 0
        if part is not None:
            ri0 = int(part['nrec']); X = list(part['X']); LP = list(part['LP']); accs = list(part['accs']); sw = list(part['sw']); part = None
        for ri in range(ri0, a.records_per_block):
            for _ in range(a.steps_per_record):
                x, lp, acc = do_step(x, lp, step)
                iters += 1
                accs.append(acc)
                if iters % 4 == 0:
                    j = rng.integers(0, 13, size=C); k = 13 + rng.integers(0, 13, size=C); logu = np.log(rng.uniform(size=C))
                    x, lp, ks = swap(jnp.asarray(x), jnp.asarray(lp), jnp.asarray(j), jnp.asarray(k), jnp.asarray(logu))
                    x = np.asarray(x); lp = np.asarray(lp); sw.append(float(ks) / C)
            X.append(x.copy()); LP.append(lp.copy())
            atomic_savez(os.path.join(a.outdir, 'partial_block.npz'), block=b, nrec=ri + 1, X=np.array(X), LP=np.array(LP),
                         accs=np.array(accs), sw=np.array(sw), x_cur=x, lp_cur=lp, step=step, iters=iters,
                         rng_state=np.array(rng.bit_generator.state, dtype=object))
        X = np.array(X); LP = np.array(LP)
        dg = diagnostics(X.reshape(-1, 2 * N))
        dg = {k: v.reshape(X.shape[:2]) for k, v in dg.items()}
        acc = float(np.mean(accs))
        atomic_savez(os.path.join(a.outdir, f'block_{b:03d}.npz'), x=X, logabs=LP, acc=acc, swap_acc=(float(np.mean(sw)) if sw else np.nan),
                     iters_end=iters, step=step, **dg)
        if b < a.adapt_blocks:
            step *= float(np.exp(np.clip(acc - target, -0.3, 0.3)))
        atomic_savez(sp_, x=x, lp=lp, step=step, rng_state=np.array(rng.bit_generator.state, dtype=object))
        meta = json.load(open(mp)); meta['completed_blocks'] = b + 1; meta['iters'] = iters; meta['step'] = step; atomic_json(mp, meta)
        pp_ = os.path.join(a.outdir, 'partial_block.npz')
        if os.path.exists(pp_): os.remove(pp_)
        print(f'[BLOCK {b+1}/{a.blocks}] iters={iters} acc={acc:.3f} step={step:.3f} logpsi={LP.mean():.2f} rg={dg["rg"].mean():.4f} '
              f'mind={dg["mind"].mean():.4f} dt={time.time()-tb:.1f}s rss={rss():.2f}GB', flush=True)
    print('[DONE]', time.time() - t0, flush=True)

if __name__ == '__main__':
    main()
