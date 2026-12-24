#!/usr/bin/env python3
"""O-08: local energies on recorded configurations of direct.py walks (every --stride-th record),
reverse-mode Hessian kinetic parts from the verifier's continuum module (E_loc, T_lap, T_grad), no fwdlap.
Checkpointed per chunk in energy_state so it warm-starts."""
import os, sys, json, time, argparse, glob, resource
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

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--rundir', required=True)
    ap.add_argument('--stride', type=int, default=1, help='use every stride-th record')
    ap.add_argument('--skip-records', type=int, default=0, help='discard this many initial records (burn-in)')
    ap.add_argument('--chunk', type=int, default=4)
    ap.add_argument('--params', default='scaled_310052.npz')
    ap.add_argument('--max-wall-s', type=float, default=2700.0)
    a = ap.parse_args()
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    inst = json.load(open(os.path.join(here, 'instance.json')))
    st = EX.load_state('jax:' + os.path.join(here, 'state.py') + ':build', os.path.join(here, a.params), inst)
    cell = C.cell_from_instance(inst); n = cell.n
    ew = C.Ewald.build(cell.A)
    el = jax.jit(C.local_energy_parts_fn(st.model, st.variables, cell, ew, 'hessian'))
    meta = json.load(open(os.path.join(a.rundir, 'meta.json')))
    blocks = []
    for b in range(meta['completed_blocks']):
        z = np.load(os.path.join(a.rundir, f'block_{b:03d}.npz'))
        blocks.append(z['x'])
    X = np.concatenate(blocks, 0)  # (records, chains, 52)
    R = X.shape[0]
    rec_idx = np.arange(a.skip_records, R, a.stride)
    tag = f's{a.stride}_k{a.skip_records}'
    outp = os.path.join(a.rundir, f'energy_{tag}.npz')
    flat = X[rec_idx].reshape(-1, X.shape[-1])
    M = len(flat)
    if os.path.exists(outp):
        z = np.load(outp); E = list(z['e']); TL = list(z['tl']); TG = list(z['tg'])
        if len(z['rec_idx']) != len(rec_idx) or not np.array_equal(z['rec_idx'], rec_idx):
            print('[WARN] stored selection differs; restarting'); E, TL, TG = [], [], []
    else:
        E, TL, TG = [], [], []
    done = len(E)
    print(f'[ENERGY] {a.rundir} records {len(rec_idx)} of {R}, configs {M}, done {done}', flush=True)
    while done < M:
        if time.time() - t0 > a.max_wall_s - 120:
            print('[WALL] stop', done, '/', M, flush=True); break
        e, tl, tg = (np.asarray(v) for v in el(jnp.asarray(flat[done:done + a.chunk])))
        E.extend(e.tolist()); TL.extend(tl.tolist()); TG.extend(tg.tolist()); done = len(E)
        atomic_savez(outp, e=np.real(np.asarray(E)), tl=np.real(np.asarray(TL)), tg=np.real(np.asarray(TG)), rec_idx=rec_idx,
                     nrec=len(rec_idx), chains=X.shape[1], complete=(done >= M))
        U = 1e6 / n
        print(f'[E {done}/{M}] E={np.real(np.asarray(E)).mean()*U:.2f} t={time.time()-t0:.0f}s rss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f}GB', flush=True)
    print('[DONE]', done, M, time.time() - t0, flush=True)

if __name__ == '__main__':
    main()
