import sys; sys.path.insert(0, "/workspace/c01_58_90")
import json, numpy as np, jax, jax.numpy as jnp
from common import baseline, load_module
import energy_defs
out={}
for n, d in ((58, 'pkg/square_58_P_29_29_30'), (90, 'pkg/square_90_P_45_45_30')):
    la, cell, ew, fn, params = baseline(n)
    L = float(cell.A[0, 0])
    mod = load_module(f'/workspace/c01_58_90/{d}/state.py', f'pkg{n}')
    inst = json.load(open(f'/workspace/hubbard/qmbl/data/HEG2D/square_{n}_P_{n//2}_{n//2}_30.json'))
    pk = mod.build(inst); pp = dict(np.load(f'{d}/params.npz'))
    F = energy_defs.make_F(n, 'frozen_half')
    rng = np.random.default_rng(7)
    X = rng.uniform(0, L, (6, n * 2))
    s1, l1 = pk(pp, jnp.asarray(X))
    ref = np.array([float(la(jnp.asarray(x))[0] + F(jnp.asarray(x))) for x in X])
    sb = np.array([float(la(jnp.asarray(x))[1]) for x in X])
    dl = float(np.max(np.abs(np.asarray(l1) - ref)))
    # scale 0 reproduces baseline
    pp0 = dict(pp); pp0['scale'] = np.array(0.0)
    s0, l0 = pk(pp0, jnp.asarray(X))
    d0 = float(np.max(np.abs(np.asarray(l0) - np.array([float(la(jnp.asarray(x))[0]) for x in X]))))
    sm = bool(np.all(np.asarray(s1) == sb) and np.all(np.asarray(s0) == sb))
    out[n] = dict(max_abs_dlog_vs_research=dl, max_abs_dlog_scale0_vs_baseline=d0, signs_match=sm)
    print(n, out[n], flush=True)
json.dump(out, open('res/parity_pkg.json', 'w'), indent=1)
