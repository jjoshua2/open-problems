"""<S^2> of the packaged state and of modified copies that isolate where the spin contamination sits.
Modes:
  base       packaged state
  detbf      all Jastrow terms switched off (pair u, plane-wave p/ps, three-body/neural Jastrow): determinant x backflow only
  bf_sym     spin-dependent backflow made spin independent (eta_par <- eta_anti; neural backflow off), Jastrow kept
  detbf_bfsym  detbf + bf_sym: spin-independent backflow determinant; must give <S^2> = 0 if the estimator and symmetry are right
  ps_off     spin plane-wave Jastrow off
  eta_sym    eta_par <- eta_anti (Jastrow kept)
  nnbf_off   neural backflow off
Samples: configurations from the given bank (drawn from |psi_base|^2)."""
import sys, json, numpy as np, jax, jax.numpy as jnp, core
from s2eval import stats

name = sys.argv[1]; bank = sys.argv[2]; nconf = int(sys.argv[3]); modes = sys.argv[4].split(',')
stride = int(sys.argv[5]) if len(sys.argv) > 5 else 1
inst, f, par = core.load(name); n = inst['n_sites']; m = n // 2; rs = float(inst['params']['rs'])
z = np.load(bank); X = z['x'].astype(float).reshape(-1, n, 2)
if 'chains' in z.files: chains = z['chains']
else:
    B = z['x'].shape[0]; chains = np.repeat(np.arange(B), z['x'].shape[1])
X = X[::stride][:nconf]; chains = chains[::stride][:nconf]
I, J = [a.ravel() for a in np.meshgrid(np.arange(m), np.arange(m, n), indexing='ij')]

def flat(p, pre=''):
    if isinstance(p, dict):
        for k, v in p.items(): yield from flat(v, pre + k + '/')
    else: yield pre[:-1], p
def unflat(d):
    out = {}
    for k, v in d.items():
        p = k.split('/'); q = out
        for s in p[:-1]: q = q.setdefault(s, {})
        q[p[-1]] = v
    return out

def modify(mode):
    P = {k: np.array(v) for k, v in flat(par)}
    find = lambda suf: [k for k in P if k.split('/')[-1] == suf]
    is26_50 = bool(find('uc'))
    if 'detbf' in mode:
        for k in find('u_par') + find('u_anti') + find('uc') + find('p') + find('ps') + find('c3') + find('nn_a') + find('triad') + find('theta'):
            P[k] = np.zeros_like(P[k])
        if is26_50:
            for k in find('a'): P[k] = np.zeros_like(P[k])
    if 'ps_off' in mode:
        for k in find('ps'): P[k] = np.zeros_like(P[k])
        if is26_50:
            for k in find('p'): P[k] = P[k].copy(); P[k][8:16] = 0
    if 'bf_sym' in mode or 'eta_sym' in mode:
        ep, ea = find('eta_par'), find('eta_anti')
        if ep and ea: P[ep[0]] = P[ea[0]].copy()
        for k in find('ec'): P[k] = P[k].copy(); P[k][0] = P[k][1]
    if 'bf_sym' in mode or 'nnbf_off' in mode:
        for k in find('bf_c') + find('bc'): P[k] = np.zeros_like(P[k])
    return jax.tree.map(jnp.asarray, unflat(P))

out = {}
for mode in modes:
    p = modify(mode)
    def one(x, p=p):
        y = jnp.repeat(x[None], len(I), 0); r = jnp.arange(len(I))
        y = y.at[r, I].set(x[J]).at[r, J].set(x[I])
        s0, l0 = f(p, (x * rs).reshape(1, -1))
        s, l = f(p, (y * rs).reshape(len(I), -1))
        return m - jnp.sum(s * s0 * jnp.exp(l - l0)), l0
    g = jax.jit(one)
    V = []; L0 = []
    for x in X:
        v, l0 = g(jnp.asarray(x)); V.append(float(np.ravel(v)[0])); L0.append(float(np.ravel(l0)[0]))
    V = np.array(V)
    out[mode] = stats(V, chains); out[mode]['logpsi_sd'] = float(np.std(L0))
    print(name, mode, json.dumps({k: out[mode][k] for k in ['mean', 'err_chains', 'median', 'trim99', 'n', 'logpsi_sd']}), flush=True)
json.dump(out, open(f'../out/s2det_{name}.json', 'w'), indent=1)
