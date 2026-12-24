#!/usr/bin/env python3
"""Independent measurement of a trained state from random spins: python measure.py STATE.npz SEED [--chains 1024 --burn 4096 --n 256 --gap 2 --threads 4]
Error bar from the spread of the chain means. Also reports the split R-hat of the local energy and compares 48 local energies with the
official verifier's own operator and code (score.own_local_energy_fn), in double precision through state.py."""
import argparse, json, os, sys, time
ap = argparse.ArgumentParser(); ap.add_argument('state'); ap.add_argument('seed', type=int); ap.add_argument('--chains', type=int, default=1024); ap.add_argument('--burn', type=int, default=4096)
ap.add_argument('--n', type=int, default=256); ap.add_argument('--gap', type=int, default=2); ap.add_argument('--threads', default='4'); ap.add_argument('--inst'); ap.add_argument('--out'); a = ap.parse_args()
os.environ['OMP_NUM_THREADS'] = a.threads; here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np, vmcc
z = np.load(a.state); L, h = int(z['L']), float(z['h']); per = 'per' in z and bool(z['per']); g = vmcc.Geo(L, int(z['K']), 10 ** 6, per=per); st = vmcc.State(g, vmcc.params(z, g)); rng = np.random.default_rng(a.seed)
X = rng.choice(np.array([-1, 1], np.int8), (a.chains, g.N)); S = rng.integers(1, 2 ** 63, a.chains, dtype=np.uint64); t = time.time(); tr = []
for k in range(8): st.sweep(X, S, a.burn // 8); tr.append(st.eloc(X, h).mean())
E = []; 
for k in range(a.n): acc = st.sweep(X, S, a.gap); E.append(st.eloc(X, h))
E = np.array(E); c = E.mean(0); m = a.n // 2; H = np.concatenate([E[:m], E[m:2 * m]], 1); W = H.var(0, ddof=1).mean(); B = H.mean(0).var(ddof=1) * m; R = ((m - 1) / m + B / m / W) ** .5
r = dict(state=os.path.basename(os.path.dirname(os.path.abspath(a.state))), L=L, h=h, seed=a.seed, E=E.mean(), sigma=c.std(ddof=1) / a.chains ** .5, per_site=E.mean() / g.N, sigma_per_site=c.std(ddof=1) / a.chains ** .5 / g.N, var=E.var(), n=E.size,
         tau_sweeps=float(c.var(ddof=1) * a.n / E.var() * a.gap / 2), rhat=float(R), burn_trace=[round(x, 4) for x in tr], half_difference=float(E[:m].mean() - E[m:].mean()), acc=acc, wall_s=round(time.time() - t))
if a.inst:
    V = os.environ.get('QMBL_VERIFIER', '/home/claude/w/verifier'); sys.path.insert(0, V)
    import jax; jax.config.update('jax_enable_x64', True)
    from qrec_verify import hamiltonians as HM, score as SC; ST = __import__('state_p' if per else 'state')
    inst = json.load(open(a.inst)); assert (inst['boundary'] == 'P') == per and inst['n_sites'] == g.N and inst['params']['h'] == h; sy = HM.build(inst); f = ST.build(inst); p = ST.load_params(a.state)
    class M: apply = staticmethod(lambda v, x: f(v, x))
    e2 = SC.own_local_energy_fn(sy, M, 1024)(p, X[:48]).real; e1 = st.eloc(X[:48].copy(), h); r['verifier_eloc_max_difference'] = float(np.abs(e1 - e2).max()); r['verifier_eloc_mean_difference'] = float((e1 - e2).mean())
    r['listed'] = min(q['energy'] for q in inst['rows'] if q.get('bound_type') == 'variational'); r['minus_listed_total'] = r['E'] - r['listed']; r['z'] = r['minus_listed_total'] / r['sigma']
print(json.dumps(r)); a.out and json.dump(r, open(a.out, 'w'))
