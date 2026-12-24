"""Split psi = exp(J) * D (D = product of spin-up and spin-down determinants, with backflow) for the plain
Slater-Jastrow-backflow states (26e rs 10/20, 58e rs 5) and evaluate the swap estimator on each factor separately:
  full    : S2 from psi(swap)/psi
  jas     : S2 from exp(J(swap) - J)        (spin-dependent Jastrow only, incl. spin three-body)
  det     : S2 from D(swap)/D               (determinant with spin-dependent backflow only)
Also reports the same with eta_par <- eta_anti (bfsym).  Configurations come from |psi_base|^2 banks."""
import sys, json, importlib.util, numpy as np, jax, jax.numpy as jnp, core
from s2eval import stats
name = sys.argv[1]; bank = sys.argv[2]; nconf = int(sys.argv[3])
inst = core.instance(name); n = inst['n_sites']; m = n // 2; rs = float(inst['params']['rs'])
d = core.find(name)
src = d + ('/patunz_state.py' if 'patunz_state.py' in __import__('os').listdir(d) else '/state.py')
spec = importlib.util.spec_from_file_location('sj', src); sj = importlib.util.module_from_spec(spec); spec.loader.exec_module(sj)
base = sj.build(inst)
inst2, f_full, par = core.load(name)
P = {k: np.asarray(v) for k, v in core.unflatten(np.load(core.find(name) + '/params.npz')).items()} if not isinstance(par, dict) else None
flat = {}
def fl(p, pre=''):
    if isinstance(p, dict):
        for k, v in p.items(): fl(v, pre + k + '/')
    else: flat[pre[:-1]] = np.asarray(p)
fl(par)
has_c3 = 'c3' in flat
if has_c3:
    sys.path.insert(0, d); import features_spin3 as FS
    L = np.sqrt(np.pi * n) * rs
    F3, _ = FS.make(n, m, L, rs)
pbase = {k: jnp.asarray(flat[k]) for k in ['u_par', 'u_anti', 'eta_par', 'eta_anti', 'p']}

def parts(x, bfsym=False, drop_jastrow=False):
    pb = dict(pbase)
    if bfsym: pb['eta_par'] = pb['eta_anti']
    s_b, l_b = base(pb, x[None])
    # determinant-only: zero Jastrow coefficients of the base SJB
    pd = dict(pb); pd['u_par'] = jnp.zeros_like(pb['u_par']); pd['u_anti'] = jnp.zeros_like(pb['u_anti']); pd['p'] = jnp.zeros_like(pb['p'])
    s_d, l_d = base(pd, x[None])
    return s_b[0], l_b[0], s_d[0], l_d[0]

parts = jax.jit(parts, static_argnums=(1, 2))
full_fn = jax.jit(lambda x: f_full(par, x[None]))
I, J = [a.ravel() for a in np.meshgrid(np.arange(m), np.arange(m, n), indexing='ij')]
z = np.load(bank); X = z['x'].astype(float).reshape(-1, n, 2)[:nconf]
chains = z['chains'][:nconf] if 'chains' in z.files else np.repeat(np.arange(z['x'].shape[0]), z['x'].shape[1])[:nconf]

def evaluate(bfsym):
    R = {'full': [], 'base_sjb': [], 'det': [], 'jas': []}
    for x in X:
        xx = x * rs
        Y = np.repeat(xx[None], len(I), 0); r = np.arange(len(I))
        Y[r, I] = xx[J]; Y[r, J] = xx[I]
        sf, lf = [np.asarray(v) for v in full_fn(jnp.asarray(xx))]
        sfY, lfY = [np.asarray(v) for v in f_full(par, jnp.asarray(Y))]
        R['full'].append(m - np.sum(sfY * sf[0] * np.exp(lfY - lf[0])))
        vals = {}
        for tag, pts in (('0', xx[None]), ('Y', Y)):
            sb, lb, sd_, ld = [], [], [], []
            for y in pts:
                a = parts(jnp.asarray(y), bfsym)
                sb.append(float(a[0])); lb.append(float(a[1])); sd_.append(float(a[2])); ld.append(float(a[3]))
            vals[tag] = (np.array(sb), np.array(lb), np.array(sd_), np.array(ld))
        sb0, lb0, sd0, ld0 = vals['0']; sbY, lbY, sdY, ldY = vals['Y']
        R['base_sjb'].append(m - np.sum(sbY * sb0[0] * np.exp(lbY - lb0[0])))
        R['det'].append(m - np.sum(sdY * sd0[0] * np.exp(ldY - ld0[0])))
        # Jastrow ratio = (psi_base / D) ratio, using full packaged state over determinant-only
        if not bfsym:
            lj0 = np.ravel(lf)[0] - ld0[0]; ljY = lfY - ldY
            sj0 = np.ravel(sf)[0] * sd0[0]; sjY = sfY * sdY
            R['jas'].append(m - np.sum(sjY * sj0 * np.exp(ljY - lj0)))
    return {k: stats(np.array(v), chains) for k, v in R.items() if len(v)}

out = {}
for bfsym in (False, True):
    res = evaluate(bfsym)
    tag = 'bfsym' if bfsym else 'orig'
    out[tag] = res
    for k, v in res.items():
        print(name, tag, k, 'S2 %+.3f +- %.3f  median %+.3f  trim99 %+.3f' % (v['mean'], v['err_chains'], v['median'], v['trim99']), flush=True)
json.dump(out, open(f'../out/s2split_{name}.json', 'w'), indent=1)
