"""Attribute <S^2> (all up-down swap estimator) to parts of the state, using cusp-safe modifications only.
Variants (spin dependence switched off without changing short-distance cusps):
  base            : packaged state
  detbf           : Jastrow switched off entirely (pair u, plane-wave p/ps, neural/three-body Jastrow) -> determinant x backflow factor only
  jastrow_only    : determinant replaced by 1 (orbitals constant) -> Jastrow factor only (should give ~N/2 if Jastrow carries no spin exchange... )
  ps_off          : spin plane-wave Jastrow coefficients set to 0
  eta_sym         : parallel backflow eta set equal to antiparallel eta (backflow made spin independent)
  nnbf_off        : neural backflow switched off
  spinjast_off    : spin-dependent Jastrow pieces other than the cusp pair factor (ps, neural Jastrow, three-body spin terms) off
Each variant is evaluated on the same configurations drawn from |psi_base|^2."""
import sys, json, numpy as np, jax, jax.numpy as jnp, core
from s2eval import stats

name = sys.argv[1]; bank = sys.argv[2]; nconf = int(sys.argv[3]); variants = sys.argv[4].split(',')
inst, f, par = core.load(name); n = inst['n_sites']; m = n // 2; rs = float(inst['params']['rs'])
z = np.load(bank); X = z['x'].astype(float).reshape(-1, n, 2)[:nconf]
chains = z['chains'][:nconf] if 'chains' in z.files else np.arange(len(X))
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

def modify(par, variant):
    P = {k: np.array(v) for k, v in flat(par)}
    find = lambda suf: [k for k in P if k.split('/')[-1] == suf]
    is26_50 = bool(find('uc'))
    v = variant
    if v in ('ps_off', 'spinjast_off'):
        for k in find('ps'): P[k] = np.zeros_like(P[k])
        if is26_50:
            for k in find('p'): P[k] = P[k].copy(); P[k][8:16] = 0
    if v == 'spinjast_off':
        for k in find('c3') + find('nn_a') + find('triad') + find('theta'): P[k] = np.zeros_like(P[k])
        if is26_50:
            for k in find('a'): P[k] = np.zeros_like(P[k])
    if v == 'eta_sym':
        ep, ea = find('eta_par'), find('eta_anti')
        if ep and ea: P[ep[0]] = P[ea[0]].copy()
        for k in find('ec'): P[k] = P[k].copy(); P[k][0] = P[k][1]
    if v == 'nnbf_off':
        for k in find('bf_c') + find('bc'): P[k] = np.zeros_like(P[k])
    return jax.tree.map(jnp.asarray, unflat(P)), P

out = {}
for variant in variants:
    p, P = modify(par, variant)
    if variant == 'detbf':
        # rebuild a Jastrow-free function by wrapping: use modified params with Jastrow coefficients zeroed where possible,
        # and subtract the Jastrow by evaluating log|psi| and removing J explicitly is not generic; instead use dedicated builders.
        raise SystemExit('detbf handled by s2det.py')
    def one(x, p=p):
        y = jnp.repeat(x[None], len(I), 0); r = jnp.arange(len(I))
        y = y.at[r, I].set(x[J]).at[r, J].set(x[I])
        s0, l0 = f(p, (x * rs).reshape(1, -1))
        s, l = f(p, (y * rs).reshape(len(I), -1))
        return m - jnp.sum(s * s0 * jnp.exp(l - l0))
    g = jax.jit(one)
    V = np.array([float(g(jnp.asarray(x))) for x in X])
    out[variant] = stats(V, chains)
    print(name, variant, json.dumps({k: out[variant][k] for k in ['mean', 'err_chains', 'median', 'trim99', 'n']}), flush=True)
json.dump(out, open(f'../out/s2parts_{name}.json', 'w'), indent=1)
