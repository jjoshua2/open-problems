"""Local energy (hartree, total) of a packaged state with the verifier's Ewald sum and a hessian-trace kinetic energy (no fwdlap)."""
import sys, numpy as np, jax, jax.numpy as jnp, core
sys.path.insert(0, '/workspace/hubbard/verifier')
from qrec_verify.continuum import Ewald, cell_from_instance

def make_eloc(f, par, inst):
    n = inst['n_sites']; d = 2
    cell = cell_from_instance(inst); ew = Ewald.build(cell.A); pe = ew.energy_fn(n)
    def lp(x):
        s, l = f(par, x[None])
        return l[0]
    def one(x):
        g = jax.jacfwd(lp)(x); h = jax.hessian(lp)(x)
        ke = -0.5 * (jnp.trace(h) + jnp.sum(g * g))
        return jnp.real(ke) + pe(x), jnp.real(ke), pe(x)
    return jax.jit(one)

if __name__ == '__main__':
    import time
    name = sys.argv[1]; per = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    inst, f, par = core.load(name); n = inst['n_sites']
    z = np.load(f'../banks/{name}.npz'); X = z['x'].astype(float).reshape(-1, n, 2)
    g = make_eloc(f, par, inst)
    t = time.time(); E = []
    for a in X[:per]:
        e, k, p = g(jnp.asarray((a * float(inst["params"]["rs"])).reshape(-1))); E.append(float(e))
    E = np.array(E)
    print(name, 'n', len(E), 'E/e %.6g Ha  sd %.3g  sec/config %.3f' % (E.mean() / n, E.std(), (time.time() - t) / len(E)), 'uHa/e', E.mean() / n * 1e6, flush=True)
