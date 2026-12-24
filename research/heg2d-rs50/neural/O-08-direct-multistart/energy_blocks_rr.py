#!/usr/bin/env python3
"""O-08: local energies (verifier continuum, reverse-mode Hessian kinetic parts, no fwdlap) on every
--stride-th record of every recorded block of the direct.py walks in --rundirs. Each (rundir, block) is
checkpointed to <rundir>/eblock_<b>_s<stride>.npz (round-robin across rundirs), so new blocks are appended and old results are reused."""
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

ap = argparse.ArgumentParser()
ap.add_argument('--rundirs', nargs='+', required=True)
ap.add_argument('--stride', type=int, default=1)
ap.add_argument('--chunk', type=int, default=4)
ap.add_argument('--params', default='scaled_310052.npz')
ap.add_argument('--follow', action='store_true', help='keep polling for new blocks until --max-wall-s')
ap.add_argument('--max-wall-s', type=float, default=2400.0)
a = ap.parse_args()
t0 = time.time()
here = os.path.dirname(os.path.abspath(__file__))
inst = json.load(open(os.path.join(here, 'instance.json')))
st = EX.load_state('jax:' + os.path.join(here, 'state.py') + ':build', os.path.join(here, a.params), inst)
cell = C.cell_from_instance(inst); n = cell.n
ew = C.Ewald.build(cell.A)
el = jax.jit(C.local_energy_parts_fn(st.model, st.variables, cell, ew, 'hessian'))
U = 1e6 / n

def pending():
    # round-robin across rundirs, in order of increasing block count already scored per dir,
    # so every start gets energy blocks even when sampling outpaces scoring
    per = {}
    for d in a.rundirs:
        lst = []; done = 0; b = 0
        while os.path.exists(os.path.join(d, f'block_{b:03d}.npz')):
            tag = os.path.join(d, f'eblock_{b:03d}_s{a.stride}.npz')
            if not os.path.exists(tag) or not bool(np.load(tag)['complete']):
                lst.append((d, b, tag))
            else:
                done += 1
            b += 1
        per[d] = (done, lst)
    out = []
    order = sorted(a.rundirs, key=lambda d: per[d][0])
    k = 0
    while any(per[d][1] for d in a.rundirs):
        for d in order:
            if per[d][1]:
                out.append(per[d][1].pop(0))
    return out

while True:
    todo = pending()
    if not todo:
        if a.follow and time.time() - t0 < a.max_wall_s - 60:
            time.sleep(60); continue
        break
    for d, b, tag in todo:
        z = np.load(os.path.join(d, f'block_{b:03d}.npz'))
        X = z['x']; R, Cn = X.shape[:2]
        recs = np.arange(0, R, a.stride)
        flat = X[recs].reshape(-1, X.shape[-1])
        if os.path.exists(tag):
            s = np.load(tag); E, TL, TG = list(s['e']), list(s['tl']), list(s['tg'])
        else:
            E, TL, TG = [], [], []
        while len(E) < len(flat):
            if time.time() - t0 > a.max_wall_s - 90:
                atomic_savez(tag, e=np.array(E), tl=np.array(TL), tg=np.array(TG), recs=recs, chains=Cn, complete=False)
                print('[WALL] stop', d, b, len(E), '/', len(flat), flush=True); sys.exit(0)
            k = len(E)
            e, tl, tg = (np.real(np.asarray(v)) for v in el(jnp.asarray(flat[k:k + a.chunk])))
            E.extend(e.tolist()); TL.extend(tl.tolist()); TG.extend(tg.tolist())
            atomic_savez(tag, e=np.array(E), tl=np.array(TL), tg=np.array(TG), recs=recs, chains=Cn, complete=(len(E) >= len(flat)))
        print(f'[E] {d} block {b}: {len(flat)} cfgs, E={np.mean(E)*U:.2f} uHa/e, t={time.time()-t0:.0f}s, '
              f'rss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f}GB', flush=True)
print('[DONE]', time.time() - t0, flush=True)
