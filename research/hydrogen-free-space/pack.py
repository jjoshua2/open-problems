"""Training checkpoint -> npz for state.py, with the reference constants (they shift log|psi|, nothing else)."""
import sys, pickle, jax, inspect
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, numpy as np, wf
s = pickle.load(open(sys.argv[1], 'rb')); p = jax.tree.map(lambda a: np.asarray(a, np.float64), s['p']); p.pop("ref", None); n = s['n']; o = {}
q = inspect.getsource(wf.logpsi); q = q[:q.index("    # pairing determinants")]+"    return jnp.mean(jnp.tanh(_lin(j['l1'], h)), 0), jnp.mean(n1+n2, 0), jnp.mean((n1-n2)**2, 0)\n"
ns = dict(wf.__dict__); exec(q, ns); acc = []
for i, R in enumerate(s['R']):
    g = wf.geometry(p, jnp.asarray(wf.sheet(2, R) if '--sheet' in sys.argv else wf.chain(n, R)))
    acc.append([np.asarray(a).mean(0) for a in jax.vmap(lambda y: ns['logpsi'](p, g, y))(jnp.asarray(s['x'][i][:64], jnp.float64))])
p['ref'] = dict(zip("lnm", [np.mean([a[k] for a in acc], 0) for k in range(3)]))
def w(k, v):
    if isinstance(v, dict): [w(k+[a], b) for a, b in v.items()]
    elif isinstance(v, list): [w(k+[str(i)], b) for i, b in enumerate(v)]
    else: o['/'.join(k)] = np.asarray(v, np.float64)
w([], p); np.savez(sys.argv[2], **o)
