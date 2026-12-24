#!/usr/bin/env python3
"""O-08: fresh direct all-electron Metropolis walk on |psi|^2 of the 26e rs50 Coulomb 8 state (JAX float64),
from one start family (uniform / crystal / compressed / expanded). Records log|psi|, structure diagnostics and
walker positions every recorded sweep; local energies (reverse-mode Hessian parts: E_loc, T_lap, T_grad) are
evaluated separately by energy.py. Checkpointed per block (walkers, RNG, step, sweep count) so it warm-starts."""
import os, sys, json, time, argparse, resource
try:
    open('/proc/self/oom_score_adj', 'w').write('1000')
except Exception:
    pass
import numpy as np
sys.path.insert(0, '/workspace/hubbard/verifier')
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
from qrec_verify import continuum as C, external as EX

def atomic_savez(path, **kw):
    tmp = path + '.tmp.npz'; np.savez(tmp, **kw); os.replace(tmp, path)

def atomic_json(path, obj):
    tmp = path + '.tmp'; json.dump(obj, open(tmp, 'w'), indent=1); os.replace(tmp, path)

def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6

def triangular_lattice(n, L, rng):
    # 26 = 2 x 13: triangular lattice with primitive vectors (1,0), (1/2, sqrt3/2), supercell (5,1),(0,5)? area 25 -> not.
    # Use a 26-site commensurate supercell of the triangular lattice: vectors (5,1) and (-1,5): det = 26.
    a1 = np.array([5.0, 1.0]); a2 = np.array([-1.0, 5.0])
    pts = []
    for i in range(-8, 9):
        for j in range(-8, 9):
            pts.append([i, j])
    pts = np.array(pts, float)
    B = np.array([[1.0, 0.5], [0.0, np.sqrt(3) / 2]])
    S = np.array([[5.0, -1.0], [1.0, 5.0]])
    Sinv = np.linalg.inv(S)
    sel = []
    for p in pts:
        f = Sinv @ p
        if np.all(f >= -1e-9) and np.all(f < 1 - 1e-9):
            sel.append(B @ p)
    sel = np.array(sel)
    assert len(sel) == 26, len(sel)
    # map supercell to the square: fractional coords in supercell -> [0,1)^2 (affine; keeps periodicity)
    frac = (Sinv @ np.linalg.solve(B, sel.T)).T
    xy = frac * L
    return xy

def make_start(kind, chains, n, L, rng, c):
    if kind == 'uniform':
        return rng.uniform(0, L, size=(chains, 2 * n))
    if kind == 'crystal':
        lat = triangular_lattice(n, L, rng)
        # spin assignment: alternate roughly; up = first 13, down = last 13 by checkerboard on index
        idx = np.arange(26)
        up = idx[::2][:13]; dn = np.array([i for i in idx if i not in up])
        out = []
        for ch in range(chains):
            th = 0.0
            R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
            p = lat @ R.T
            shift = rng.uniform(0, L, size=2)
            jit = 0.08 * (L / np.sqrt(n)) * rng.normal(size=p.shape)
            p = (p + jit + shift) % L
            pu = p[rng.permutation(up)]; pd = p[rng.permutation(dn)]
            out.append(np.concatenate([pu, pd]).reshape(-1))
        return np.array(out)
    if kind in ('compressed', 'expanded'):
        x = rng.uniform(0, L, size=(chains, 2 * n)).reshape(chains, n, 2)
        cen = rng.uniform(0, L, size=(chains, 1, 2))
        d = x - cen; d -= L * np.round(d / L)
        y = (cen + c * d) % L
        return y.reshape(chains, 2 * n)
    raise ValueError(kind)

def diagnostics(x, n, L):
    r = x.reshape(-1, n, 2)
    out = {}
    for (h, k) in [(1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2), (5, 2), (5, -2), (2, 5), (-2, 5)]:
        ph = 2 * np.pi * (h * r[..., 0] + k * r[..., 1]) / L
        out[f'S_{h}_{k}'] = (np.cos(ph).sum(1) ** 2 + np.sin(ph).sum(1) ** 2) / n
    z = np.exp(2j * np.pi * r / L).mean(1)
    out['m2'] = (np.abs(z) ** 2).mean(1)
    # radius of gyration about circular mean (spread), in units of L
    ang = np.angle(z)
    d = r / L - ang[:, None, :] / (2 * np.pi); d -= np.round(d)
    out['rg'] = np.sqrt((d ** 2).sum(-1).mean(1))
    dd = r[:, :, None] - r[:, None]; dd -= L * np.round(dd / L); dist = np.sqrt((dd ** 2).sum(-1))
    dist[:, np.arange(n), np.arange(n)] = np.inf
    out['mind'] = dist.min((1, 2))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--start', required=True)
    ap.add_argument('--c', type=float, default=1.0)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--chains', type=int, default=16)
    ap.add_argument('--sweeps-per-record', type=int, default=4)
    ap.add_argument('--records-per-block', type=int, default=25)
    ap.add_argument('--blocks', type=int, default=40)
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--params', default='scaled_310052.npz')
    ap.add_argument('--max-wall-s', type=float, default=2700.0)
    a = ap.parse_args()
    t0 = time.time()
    os.makedirs(a.outdir, exist_ok=True)
    inst = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'instance.json')))
    here = os.path.dirname(os.path.abspath(__file__))
    st = EX.load_state('jax:' + os.path.join(here, 'state.py') + ':build', os.path.join(here, a.params), inst)
    cell = C.cell_from_instance(inst); n = cell.n; L = float(cell.A[0, 0])
    lpc = C.logpsi_fn(st.model, st.variables)
    lpb = jax.jit(lambda x: jnp.real(lpc(x)))

    @jax.jit
    def sweep(x, lp, step, noise, logu):
        # one sweep = one Metropolis attempt on each of the 2*n coordinates, in turn
        def one(i, carry):
            x, lp, k = carry
            y = x.at[:, i].add(step * noise[:, i]) % L
            ly = lpb(y)
            ok = logu[:, i] < 2 * (ly - lp)
            k = k + ok
            return jnp.where(ok[:, None], y, x), jnp.where(ok, ly, lp), k
        return jax.lax.fori_loop(0, 2 * n, one, (x, lp, jnp.zeros(x.shape[0])))

    sp_ = os.path.join(a.outdir, 'sampler_state.npz'); mp = os.path.join(a.outdir, 'meta.json')
    if os.path.exists(sp_) and os.path.exists(mp):
        meta = json.load(open(mp)); stt = np.load(sp_, allow_pickle=True)
        x, lp, step = stt['x'], stt['lp'], float(stt['step'])
        rng = np.random.default_rng(); rng.bit_generator.state = stt['rng_state'].item()
        start = int(meta['completed_blocks']); sweeps = int(meta['sweeps'])
        pp_ = os.path.join(a.outdir, 'partial_block.npz')
        part = None
        if os.path.exists(pp_):
            pz = np.load(pp_, allow_pickle=True)
            if int(pz['block']) == start and int(pz['nrec']) > 0:
                part = pz
                x, lp, step = pz['x_cur'], pz['lp_cur'], float(pz['step'])
                rng.bit_generator.state = pz['rng_state'].item(); sweeps = int(pz['sweeps'])
                print(f'[RESUME-PARTIAL] block {start} records done {int(pz["nrec"])}/{a.records_per_block}', flush=True)
        print(f'[RESUME] block {start}/{a.blocks} sweeps={sweeps}', flush=True)
    else:
        rng = np.random.default_rng(a.seed)
        x = make_start(a.start, a.chains, n, L, rng, a.c)
        lp = np.asarray(lpb(jnp.asarray(x)))
        step = 30.0
        d0 = diagnostics(x, n, L)
        atomic_savez(os.path.join(a.outdir, 'start.npz'), x=x, lp=lp, **d0)
        print(f'[START] {a.start} c={a.c} logpsi mean {lp.mean():.2f} min {lp.min():.2f} m2 {d0["m2"].mean():.4f} rg {d0["rg"].mean():.4f}', flush=True)
        sweeps = 0; start = 0
        atomic_savez(sp_, x=x, lp=lp, step=step, rng_state=np.array(rng.bit_generator.state, dtype=object))
        atomic_json(mp, {'start': a.start, 'c': a.c, 'seed': a.seed, 'chains': a.chains, 'completed_blocks': 0, 'sweeps': 0,
                         'step': step, 'params': a.params, 'sweeps_per_record': a.sweeps_per_record,
                         'records_per_block': a.records_per_block, 'blocks': a.blocks, 'L': L})

    if 'part' not in dir(): part = None
    for b in range(start, a.blocks):
        if time.time() - t0 > a.max_wall_s - 60:
            print(f'[WALL] stop before block {b}', flush=True); break
        tb = time.time(); X = []; LP = []; accs = []; ri0 = 0
        if part is not None:
            ri0 = int(part['nrec']); X = list(part['X']); LP = list(part['LP']); accs = list(part['accs']); part = None
            tb -= float(0)
        for ri in range(ri0, a.records_per_block):
            for _ in range(a.sweeps_per_record):
                noise = rng.normal(size=(a.chains, 2 * n)); logu = np.log(rng.uniform(size=(a.chains, 2 * n)))
                x, lp, k = sweep(jnp.asarray(x), jnp.asarray(lp), step, jnp.asarray(noise), jnp.asarray(logu))
                x = np.asarray(x); lp = np.asarray(lp); accs.append(float(np.sum(np.asarray(k))) / (2 * n * a.chains)); sweeps += 1
            X.append(x.copy()); LP.append(lp.copy())
            # intra-block checkpoint (O-08, 19:30 ET): survive box-wide OOM kills that hit within a block
            atomic_savez(os.path.join(a.outdir, 'partial_block.npz'), block=b, nrec=ri + 1, X=np.array(X), LP=np.array(LP),
                         accs=np.array(accs), x_cur=x, lp_cur=lp, step=step, sweeps=sweeps,
                         rng_state=np.array(rng.bit_generator.state, dtype=object))
        X = np.array(X); LP = np.array(LP)
        dg = diagnostics(X.reshape(-1, 2 * n), n, L)
        dg = {k: v.reshape(X.shape[:2]) for k, v in dg.items()}
        acc = float(np.mean(accs))
        atomic_savez(os.path.join(a.outdir, f'block_{b:03d}.npz'), x=X, logabs=LP, acc=acc, sweeps_end=sweeps, **dg)
        # adapt step only early (first 4 blocks), frozen afterwards
        if b < 4:
            if acc < 0.4: step *= 0.85
            elif acc > 0.6: step *= 1.15
        atomic_savez(sp_, x=x, lp=lp, step=step, rng_state=np.array(rng.bit_generator.state, dtype=object))
        meta = json.load(open(mp)); meta['completed_blocks'] = b + 1; meta['sweeps'] = sweeps; meta['step'] = step; atomic_json(mp, meta)
        pp_ = os.path.join(a.outdir, 'partial_block.npz')
        if os.path.exists(pp_): os.remove(pp_)
        print(f'[BLOCK {b+1}/{a.blocks}] sweeps={sweeps} acc={acc:.3f} step={step:.2f} logpsi={LP.mean():.2f} m2={dg["m2"].mean():.4f} '
              f'rg={dg["rg"].mean():.4f} S10={(0.5*(dg["S_1_0"]+dg["S_0_1"])).mean():.3f} dt={time.time()-tb:.1f}s rss={rss():.2f}GB', flush=True)
    print('[DONE]', time.time() - t0, flush=True)

if __name__ == '__main__':
    main()
