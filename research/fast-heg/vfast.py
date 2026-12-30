"""The official verifier's `score` with the C++ kernel in the two inner loops, everything else unmodified.
vfast.py PR score ... = op_verify.py score ... for the entry of pull request PR. Same random numbers, so the same chain as the
official run of that seed. What the kernel replaces: log|psi| in the Metropolis moves and the kinetic energy of the recorded
samples. What stays the entry's own JAX function: the repeat check of every block (so it compares kernel and entry), the
physics gates (one sixteenth of the compression gate, the kernel for the rest), and a check of the kernel's kinetic energy against the verifier's on recorded samples, stored in the card."""
import os, sys, json
PR = sys.argv.pop(1)
os.environ['QMBL_ISOLATE'] = '0'
from resume import *; from resume import _save, _load, _bsave, _bload
sys.path.insert(0, '/home/claude/q04/k')
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
jax.config.update('jax_compilation_cache_dir', '/home/claude/q04/jaxcache'); jax.config.update('jax_persistent_cache_min_compile_time_secs', 2.)
from par import kernel
info, _, _, K = kernel(PR)
KEPT = []
# Saving inside a block (a block of the largest cells takes a quarter of an hour): the results of the kernel calls since the last
# full save are kept by their input, so that a resumed run repeats the block from memory.
import time as _t, pickle as _p, hashlib as _h
from resume import CK
class Mid:
    f = CK + '.mid'
    def __init__(s): s.d = {}; s.new = {}; s.t = _t.time(); s.old = _p.load(open(s.f, 'rb')) if os.path.exists(s.f) else {}
    def key(s, *a): return _h.blake2b(b''.join(np.asarray(z).tobytes() for z in a), digest_size=16).digest()
    def get(s, k): return s.old.get(k)
    def put(s, k, v):
        s.new[k] = v
        if _t.time() - s.t > float(os.environ.get('CK_EVERY', '240')):
            with open(s.f + '.tmp', 'wb') as f: _p.dump(s.new, f)
            os.replace(s.f + '.tmp', s.f); s.t = _t.time()
    def block(s): s.new = {}
MID = Mid()
def _save_block(*a): _save(*a); MID.block()
def _bsave_(*a): _bsave(*a); MID.block()      # nothing of the burn-in is kept in the block's memory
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
        h = MID.key(x, la, step, jax.random.key_data(key) if jnp.issubdtype(key.dtype, jax.dtypes.prng_key) else key); r = MID.get(h)
        if r is None: r = K.run(np.asarray(x), np.asarray(la), float(step), np.asarray(d), np.asarray(u), cell.A)
        MID.put(h, tuple(np.asarray(z) for z in r)); x, la, a = r
        return x, la, jnp.asarray(a).mean(0)
    return run
# The second measurement records the kernel's forward Laplacian too, as the shared verifier's pull request 14 does (finite differences of psi
# need 2N times more work); QFD=1 takes finite differences for every sample, as the verifier's own code.
SECOND = '--second' in sys.argv     # the verifier's second measurement: one-electron moves, kinetic energy from finite differences of psi
FDK = SECOND and os.environ.get('QFD') == '1'
def _fd(x, h):
    s0, l0 = K.logpsi(x); s = np.zeros(len(x))
    for j in range(x.shape[1]):
        for sg in (1, -1):
            z = x.copy(); z[:, j] += sg * h; s1, l1 = K.logpsi(z); s += s0 * s1 * np.exp(l1 - l0) - 1
    return -.5 * s / h ** 2
def _host(cell, ewald):
    pe = jax.jit(jax.vmap(ewald.energy_fn(cell.n)))
    def f(x):
        x = np.asarray(x); h = MID.key(x); r = MID.get(h)
        if r is None: r = K.lap(x)
        MID.put(h, r); la, lap, g2 = r; t = _fd(x, CT.fd_step(cell)) if FDK else -.5 * (lap + g2)
        if len(KEPT) < 4000: KEPT.append((x[0], t[0]))
        return (t + np.asarray(pe(x))).astype(complex), t.astype(complex), .5 * g2
    return f
src = ins(src, "    eloc = jax.jit(local_energy_parts_fn(model, variables, cell, ewald, method))\n",
          "    eloc = _host(cell, ewald)\n")
src = ins(src, "    run = jax.jit(run, static_argnums=4)\n", "    run = _runner(cell, n_chains, moves)\n")
CT.__dict__.update(_bsave=_bsave_, _bload=_bload, _save=_save_block, _load=_load, EVERY=EVERY, _runner=_runner, _host=_host)
exec(compile(src, 'collect+resume+kernel', 'exec'), CT.__dict__)
if os.environ.get('QBURN'): CT.HEG['n_burn'] = int(os.environ['QBURN'])       # diagnostic only
_col = CT.collect
ENTRY = []
def _pieces(f):
    """the entry's own function on at most 128 configurations at a time (the gates ask for 4096, too much memory for 66 electrons)"""
    def g(x, m=128):
        x = np.asarray(x); o = []
        for q in range(0, len(x), m):
            z = x[q:q + m]; k = len(z); o.append(np.asarray(f(z if k == m or len(x) < m else np.concatenate([z, np.repeat(z[:1], m - k, 0)])))[:k])
        return np.concatenate(o)
    return g
def _hostlp(x):
    sg, la = K.logpsi(np.asarray(x)); return la + 1j * np.pi * (sg < 0)
def collect(model, variables, *a, **k):
    r = _col(model, variables, *a, **k)
    if not KG: r['logpsi'] = _pieces(r['logpsi'])
    if KG:       # a plain host function: jitted callbacks of this size can hang on one core
        ENTRY.append(jax.jit(CT.logpsi_fn(model, variables))); r['logpsi'] = _hostlp
    global _L; import fcntl         # at most three runs at a time in the gates of each kind: they need several GB
    while True:
        for q in '012':
            _L = open(('gates_kg.lock' if KG else 'gates.lock') + q, 'w')
            try: fcntl.flock(_L, fcntl.LOCK_EX | fcntl.LOCK_NB); return r
            except OSError: pass
        _t.sleep(5)
CT.collect = collect
from qrec_verify import molecule as MO
KM = os.environ.get('KM', 'fwdlap')       # the verifier's forward Laplacian; 'revrev', the one of an exported state, where that gives nan (19, 21)
if KM != 'fwdlap' or SECOND: MO.kinetic_methods = lambda model, second=False: ('fdpsi', KM) if second else (KM, 'fdpsi'); CT.__dict__.update(kinetic_methods=MO.kinetic_methods) if hasattr(CT, 'kinetic_methods') else None
# Entries whose JAX function is too slow for the gates (the flow states solve 64 fixed points per call): the gates then ask the
# kernel, which the repeat check ties to the entry's own function in every block, and FD_CHECK compares the kernel's kinetic
# energy with finite differences of the entry's own log psi.
KG = 'flow2d' in K.l._name or 'flow26' in K.l._name or os.environ.get('KG') == '1'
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
def _timed(mod, name):
    f = getattr(mod, name)
    def g(*a, **k):
        t = time.time(); r = f(*a, **k); print(f'[time] {name} {time.time() - t:.0f} s', flush=True); return r
    setattr(mod, name, g)
import time
# The compression gate asks for log|psi| of about 10^5 squeezed configurations. The kernel answers, and the entry's own function is
# asked for every 16th of them (every 64th from 50 electrons on, every 512th from 90 on); any difference above 1e-7 sends the whole call to the entry.
_cg, CG = CT.compression_gate, dict(n=0, checked=0, max_diff=0., sent_back=0)
def compression_gate(lp, x, n, dim, **kw):
    def h(z):
        z = np.asarray(z); a = K.logpsi(z)[1]; i = np.arange(0, len(z), 16 if n < 50 else 64 if n < 90 else 512); b = np.concatenate([np.real(np.asarray((ENTRY[0] if KG else lp)(z[i[q:q + 16]]))) for q in range(0, len(i), 16)])
        with np.errstate(invalid='ignore'): d = np.where(a[i] == b, 0., np.abs(a[i] - b))
        CG['n'] += len(z); CG['checked'] += len(i)
        if not np.all(d < 1e-7): CG['sent_back'] += len(z); return lp(z)
        CG['max_diff'] = max(CG['max_diff'], float(d.max())); return a
    return _cg(h, x, n, dim, **kw)
CT.compression_gate = compression_gate
for _n in ('hamiltonian_gate', 'continuity_gates', 'compression_gate', 'state_gates', 'collect'): _timed(CT, _n)
_timed(MO, 'kinetic_paths')
_lpe, _memo = CT.local_energy_parts_fn, {}
def local_energy_parts_fn(model, variables, cell, ewald, method='fwdlap'):   # one function object per method, so that it is compiled once
    if method not in _memo: _memo[method] = _lpe(model, variables, cell, ewald, method)
    return _memo[method]
CT.local_energy_parts_fn = local_energy_parts_fn
ev = CT.evaluate
def evaluate(inst, model, variables, **k):
    c = k.get('chunk', 64)
    card = ev(inst, model, variables, **k)
    card['compression_kernel'] = CG
    card['kinetic_recorded'] = 'finite differences of psi, from the kernel' if FDK else "the kernel's forward Laplacian"
    if KEPT and KG:
        x, t = KEPT[-1]; nc = len(x); h = 1.5e-3 * inst['params']['rs']; f = jax.jit(CT.logpsi_fn(model, variables)); B = 8
        X = np.concatenate([x[None]] + [x[None] + s * h * np.eye(nc) for s in (-2, -1, 1, 2)]); X = np.concatenate([X, np.repeat(X[:1], -len(X) % B, 0)])
        l = np.concatenate([np.asarray(f(X[i:i + B])).real for i in range(0, len(X), B)]); a, b, c2, d = l[1:4 * nc + 1].reshape(4, nc)
        tv = -.5 * np.sum((-a + 16 * b - 30 * l[0] + 16 * c2 - d) / 12 / h ** 2 + ((a - 8 * b + 8 * c2 - d) / 12 / h) ** 2)
        card['kernel_check'] = {'samples': 1, 'finite_difference_of_entry': float(tv), 'kernel': float(t), 'rel_diff_kinetic': float(abs(tv / t - 1))}
    elif KEPT:
        cell = CT.cell_from_instance(inst)
        pick = KEPT[::max(1, len(KEPT) // 32)][:32]; x = np.stack([a for a, _ in pick]); t = np.array([b for _, b in pick])
        g = min(c, 64, len(x)); f = jax.jit(CT.local_energy_parts_fn(model, variables, cell, CT.Ewald.build(cell.A), KM)); m = len(x) // g * g   # the function kinetic_paths compiled
        tv = np.concatenate([np.asarray(f(jnp.asarray(x[i:i + g]))[1]).real for i in range(0, m, g)])
        r = float(np.max(np.abs(tv - t[:m]) / np.maximum(1, np.abs(tv)))) if m else None
        card['kernel_check'] = {'samples': m, 'max_rel_diff_kinetic': r}
        assert r is None or r < 1e-6, r
    card['evaluator'] = "verifier's evaluate(); C++ kernel for log|psi| in the moves and for the kinetic energy (jjoshua2/open-problems, research/fast-heg)"
    return card
CT.evaluate = evaluate
if __name__ == '__main__': sys.exit(op_verify.main())
