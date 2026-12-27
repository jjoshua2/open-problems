#!/usr/bin/env python3
"""Direct single-spin-flip measurement of a trained state from random spins, with the verifier's Hill tail index.
python meas2.py STATE.npz SEED [--chains 512 --burn 1024 --n 64 --gap 2]"""
import argparse, json, os, sys, time, math
os.environ.setdefault('OMP_NUM_THREADS', '1')
ap = argparse.ArgumentParser(); ap.add_argument('state'); ap.add_argument('seed', type=int); ap.add_argument('--chains', type=int, default=512)
ap.add_argument('--burn', type=int, default=1024); ap.add_argument('--n', type=int, default=64); ap.add_argument('--gap', type=int, default=2); ap.add_argument('--listed', type=float); ap.add_argument('--lsigma', type=float, default=0.0); ap.add_argument('--out'); a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np, vmcc
sys.path.insert(0, '/workspace/hubbard/verifier-rs26'); from qrec_verify.stats import hill_alpha
z = np.load(a.state); L, h = int(z['L']), float(z['h']); per = 'per' in z and bool(z['per']); g = vmcc.Geo(L, int(z['K']), 10 ** 6, per=per); st = vmcc.State(g, vmcc.params(z, g)); rng = np.random.default_rng(a.seed)
X = rng.choice(np.array([-1, 1], np.int8), (a.chains, g.N)); S = rng.integers(1, 2 ** 63, a.chains, dtype=np.uint64); t = time.time()
st.sweep(X, S, a.burn); E = []
for k in range(a.n): st.sweep(X, S, a.gap); E.append(st.eloc(X, h))
E = np.array(E); c = E.mean(0); n = E.size; se = c.std(ddof=1) / a.chains ** .5
r = dict(state=a.state, seed=a.seed, E=float(E.mean()), sigma=float(se), per_site=float(E.mean() / g.N), var=float(E.var()), n=int(n), hill_sqrt_n=hill_alpha(E, int(math.sqrt(n))), wall_s=round(time.time() - t))
if a.listed is not None:
    r['listed'] = a.listed; r['diff'] = r['E'] - a.listed; r['z_own'] = r['diff'] / se; r['z_combined'] = r['diff'] / math.hypot(se, a.lsigma)
print(json.dumps(r), flush=True); a.out and json.dump(r, open(a.out, 'w'))
