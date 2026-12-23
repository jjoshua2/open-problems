"""The official verifier's `score` with the C++ kernel in the two inner loops, everything else unmodified.
vfast.py PR score ... = op_verify.py score ... for the entry of pull request PR. Same random numbers, so the same chain as the
official run of that seed. What the kernel replaces: log|psi| in the Metropolis moves and the kinetic energy of the recorded
samples. What stays the entry's own JAX function: the repeat check of every block (so it compares kernel and entry), all
physics gates, and a check of the kernel's kinetic energy against the verifier's on recorded samples, stored in the card."""
import os, sys, json
PR = sys.argv.pop(1)
os.environ['QMBL_ISOLATE'] = '0'
from resume import *; from resume import _save, _load
sys.path.insert(0, '/home/claude/q04/k')
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
jax.config.update('jax_compilation_cache_dir', '/home/claude/q04/jaxcache'); jax.config.update('jax_persistent_cache_min_compile_time_secs', 2.)
from par import kernel
info, _, _, K = kernel(PR)
KEPT = []
def _runner(cell, n_chains, moves):
    """The same moves as collect()'s run(): the verifier's own random numbers, the kernel's log|psi|."""
    from functools import partial
    from qrec_verify.molecule import _displacement as disp
    def one(kk):
        k1, k2 = jax.random.split(kk)
        return disp(k1, (n_chains, cell.n * cell.dim), cell.n, cell.dim, moves), jnp.log(jax.random.uniform(k2, (n_chains,)))
    rnd = jax.jit(lambda key, k: jax.vmap(one)(jax.random.split(key, k)), static_argnums=1)
    def run(key, x, la, step, k):
        d, u = rnd(key, k)
        x, la, a = K.run(np.asarray(x), np.asarray(la), float(step), np.asarray(d), np.asarray(u), cell.A)
        return x, la, jnp.asarray(a).mean(0)
    return run
def _host(cell, ewald):
    pe = jax.jit(jax.vmap(ewald.energy_fn(cell.n)))
    def f(x):
        x = np.asarray(x); la, lap, g2 = K.lap(x); t = -.5 * (lap + g2)
        if len(KEPT) < 4000: KEPT.append((x[0], t[0]))
        return (t + np.asarray(pe(x))).astype(complex), t.astype(complex), .5 * g2
    return f
src = ins(src, "    eloc = jax.jit(local_energy_parts_fn(model, variables, cell, ewald, method))\n",
          "    eloc = _host(cell, ewald)\n")
src = ins(src, "    run = jax.jit(run, static_argnums=4)\n", "    run = _runner(cell, n_chains, moves)\n")
CT.__dict__.update(_save=_save, _load=_load, EVERY=EVERY, _runner=_runner, _host=_host)
exec(compile(src, 'collect+resume+kernel', 'exec'), CT.__dict__)
_col = CT.collect
def collect(model, variables, *a, **k):
    r = _col(model, variables, *a, **k)
    if KG: r['logpsi'] = jax.jit(_gatelp(model, variables))
    return r
CT.collect = collect
from qrec_verify import molecule as MO
KM = os.environ.get('KM', 'fwdlap')       # the verifier's forward Laplacian; 'revrev', the one of an exported state, where that gives nan (19, 21)
if KM != 'fwdlap': MO.kinetic_methods = lambda model, second=False: ('fdpsi', KM) if second else (KM, 'fdpsi')
# Entries whose JAX function is too slow for the gates (the flow states solve 64 fixed points per call): the gates then ask the
# kernel, which the repeat check ties to the entry's own function in every block, and FD_CHECK compares the kernel's kinetic
# energy with finite differences of the entry's own log psi.
KG = 'flow2d' in K.l._name or os.environ.get('KG') == '1'
if KG:
    lpe0 = CT.local_energy_parts_fn
    from qrec_verify import molecule as MO2
    def kin(lp, ncoord, method='fwdlap', h=1e-4):
        def f(x):
            def host(y):
                y = np.asarray(y); la, lap, g2 = K.lap(y)
                if method != 'fdpsi': return -.5 * (lap + g2), .5 * g2
                s0, l0 = K.logpsi(y); s = np.zeros(len(y))
                for j in range(ncoord):
                    for sg in (1, -1):
                        z = y.copy(); z[:, j] += sg * h; s1, l1 = K.logpsi(z); s += s0 * s1 * np.exp(l1 - l0) - 1
                return -.5 * s / h ** 2, .5 * g2
            t, g = jax.pure_callback(host, (jax.ShapeDtypeStruct((x.shape[0],), jnp.float64),) * 2, x)
            return t.astype(jnp.complex128), g
        return f
    MO2.kinetic_parts_batched = kin
    def _gatelp(model, variables):
        return lambda x: (lambda r: CT.as_logpsi(r))(_fast(model).apply(variables, jnp.asarray(x)))
def _fast(model):
    class M:
        @staticmethod
        def apply(v, x): return jax.pure_callback(lambda y: K.logpsi(np.asarray(y)), (jax.ShapeDtypeStruct((x.shape[0],), jnp.float64),) * 2, x)
    return M
ev = CT.evaluate
def evaluate(inst, model, variables, **k):
    c = k.get('chunk', 64)
    card = ev(inst, model, variables, **k)
    if KEPT and KG:
        x, t = KEPT[-1]; nc = len(x); h = 1.5e-3 * inst['params']['rs']; f = jax.jit(CT.logpsi_fn(model, variables)); B = 8
        X = np.concatenate([x[None]] + [x[None] + s * h * np.eye(nc) for s in (-2, -1, 1, 2)]); X = np.concatenate([X, np.repeat(X[:1], -len(X) % B, 0)])
        l = np.concatenate([np.asarray(f(X[i:i + B])).real for i in range(0, len(X), B)]); a, b, c2, d = l[1:4 * nc + 1].reshape(4, nc)
        tv = -.5 * np.sum((-a + 16 * b - 30 * l[0] + 16 * c2 - d) / 12 / h ** 2 + ((a - 8 * b + 8 * c2 - d) / 12 / h) ** 2)
        card['kernel_check'] = {'samples': 1, 'finite_difference_of_entry': float(tv), 'kernel': float(t), 'rel_diff_kinetic': float(abs(tv / t - 1))}
    elif KEPT:
        cell = CT.cell_from_instance(inst); from qrec_verify.molecule import kinetic_parts_batched
        pick = KEPT[::max(1, len(KEPT) // 32)][:32]; x = np.stack([a for a, _ in pick]); t = np.array([b for _, b in pick])
        g = min(c, 4); f = jax.jit(kinetic_parts_batched(CT.logpsi_fn(model, variables), cell.n * cell.dim, KM)); m = len(x) // g * g
        tv = np.concatenate([np.asarray(f(x[i:i + g])[0]).real for i in range(0, m, g)])
        r = float(np.max(np.abs(tv - t[:m]) / np.maximum(1, np.abs(tv)))) if m else None
        card['kernel_check'] = {'samples': m, 'max_rel_diff_kinetic': r}
        assert r is None or r < 1e-6, r
    card['evaluator'] = "verifier's evaluate(); C++ kernel for log|psi| in the moves and for the kinetic energy (jjoshua2/open-problems, research/fast-heg)"
    return card
CT.evaluate = evaluate
if __name__ == '__main__': sys.exit(op_verify.main())
