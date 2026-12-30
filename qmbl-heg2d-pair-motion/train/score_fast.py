"""The verifier's own evaluate() for the electron gas (its sampler, gates and statistics, unmodified files), with two
changes: (1) inside collect() the local energy comes from our hand-written forward Laplacian instead of the generic one, in
double precision and compiled (engine.py; without it model.py's), checked against the verifier's own on 8 to 64 of
the recorded samples, (2) finished energy blocks and sampler states are saved so a killed run resumes. score_fast.py STATE_PARAMS.npz SEED OUT.json [second] [min_samples]
"""

import os, sys

os.environ.setdefault('XLA_FLAGS', '--xla_force_host_platform_device_count=4 --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1')
HERE = os.path.dirname(os.path.abspath(__file__))
VD = os.environ.get('VERIFIER', '/home/user/verifier_src')
sys.path[:0] = [HERE, os.path.join(HERE, '..'), VD]
import json, time, hashlib, numpy as np, jax, jax.numpy as jnp

jax.config.update('jax_enable_x64', True)
import op_verify, state
from qrec_verify import continuum as CT, score as SC
from model import *

pf, seed, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
second = 'second' in sys.argv
ms = [int(a) for a in sys.argv[4:] if a.isdigit()]
inst = json.load(open(os.environ['INST']))
f0 = state.build(inst)
p = {k: np.asarray(v) for k, v in np.load(pf).items()}
nl = sum(k.startswith('ws') for k in p)
c = make_cfg(
    nup=int(inst['params']['N_up']),
    ndn=int(inst['params']['N_dn']),
    layers=nl,
    K=p['u'].shape[1],
    npw=p['pw'].shape[0],
    H=p['b0'].size,
    rs=float(inst['params']['rs']),
)
m = Model(c)
V = ewald_fn(c)
ND = 4
pm = lambda g: jax.pmap(lambda x: jax.lax.map(g, x))
f1 = state.build(inst)
# 128 chains: spread over the 4 cores, one configuration at a time (faster here than a big batch); same function f0
from jax.sharding import PartitionSpec as PS

mesh = jax.make_mesh((4,), ('i',))
shmap = getattr(jax, 'shard_map', None) or __import__('jax.experimental.shard_map', fromlist=['a']).shard_map


class M:
    @staticmethod
    def apply(v, x):
        one = lambda y: tuple(q[0] for q in f0(v, y[None]))
        if x.shape[0] >= 16 and FAST is not None:  # the sampler, and the last checks, which ask for 90,000 values
            return jax.pure_callback(FAST, (jax.ShapeDtypeStruct((x.shape[0],), jnp.float64),) * 2, x)
        if x.shape[0] == 128:
            return shmap(lambda z: jax.lax.map(one, z), mesh=mesh, in_specs=PS('i'), out_specs=PS('i'))(x)
        if x.shape[0] >= 16 and x.shape[0] % 4 == 0:  # the gates ask for many values at once: the same map, a quarter of it on each core
            return shmap(lambda z: jax.lax.map(one, z), mesh=mesh, in_specs=PS('i'), out_specs=PS('i'))(x)
        if x.shape[0] >= 16:
            return jax.lax.map(one, x)
        return f0(v, x)


# the sampler's log psi and the local energy come from compiled copies of the state: engine.py in double precision, or without AVX-512 psi.cpp and the
# trainer's JAX Laplacian. log psi is compared with state.py here, the energy with the verifier's own at the end, and the repeat gate checks both
FAST, E = None, None
if not os.environ.get('SLOW'):
    try:
        from engine import Engine

        E = Engine(c, p, 'double')
        if 'spin0' in p:  # the part of total spin 0, a sum over exchanges
            from engine import SpinZero

            E = SpinZero(E, float(p['spin0']))  # double precision in the sampler too: the verifier asks for log psi of old samples again, to 1e-8
        _q = lambda x: tuple(E.run(p, x, 0)[1::-1])
    except Exception as e:
        print('no compiled engine:', e)
    if E is None and os.path.exists(os.path.join(HERE, 'libpsi.so')):
        from cpsi import Psi

        _q = Psi(c, p)
        E = False
    if E is not None:
        FAST = lambda x: _q(np.asarray(x))
        _x = np.random.default_rng(1).uniform(size=(64, 2 * c.n)) * c.L * c.rs
        _a = f0(p, jnp.asarray(_x))
        _b = _q(_x)
        print(
            'compiled log psi against state.py on 64 random configurations: largest difference',
            np.abs(np.asarray(_a[1]) - _b[1]).max(),
            bool((np.asarray(_a[0]) == _b[0]).all()),
            flush=True,
        )
rs2 = c.rs**2


def parts(x):
    la, g, l = m.lap(p, x)
    g2 = jnp.sum(g * g)
    v = V(x)
    return -0.5 * (l + g2) / rs2 + v, -0.5 * (l + g2) / rs2, 0.5 * g2 / rs2


fast = pm(parts)
if E:

    def fast(x):
        e, _, _, l, g = E.energy(p, x.reshape(-1, x.shape[-1]))
        return e, l + g, -g


cache = out + '.blocks'
os.makedirs(cache, exist_ok=True)
orig = CT.local_energy_parts_fn
inside = [False]
cnt = [0]
kept = []


def patched(model, variables, cell, ew, method='fwdlap'):
    if not inside[0]:
        return orig(model, variables, cell, ew, method)

    def g(x):  # called through jax.jit by collect(): made a no-op below
        x = np.asarray(x)
        h = hashlib.sha256(x.tobytes()).hexdigest()[:16]
        fn = f'{cache}/{cnt[0]:05d}_{h}.npz'
        cnt[0] += 1
        if os.path.exists(fn):
            d = np.load(fn)
            r = d['e'], d['tl'], d['tg']
        else:
            r = [np.asarray(a).ravel() for a in fast(x.reshape(ND, -1, x.shape[1]))]
            np.savez(fn, e=r[0], tl=r[1], tg=r[2])
        kept.append((x[:1], r[0][:1]))
        if cnt[0] % 8 == 0:
            print(f'block {cnt[0]} mean {np.mean(r[0])/c.n:.6f} t {time.time()-T0:.0f}', flush=True)
        return r[0].astype(complex), r[1].astype(complex), r[2]

    g.host = True
    return g


CT.local_energy_parts_fn = patched
jit0 = jax.jit
NB = [None]


def jit(f, *a, **k):
    if getattr(f, 'host', False):
        return f
    g = jit0(f, *a, **k)
    if getattr(f, '__name__', '') != 'run':
        return g
    n = [0]
    ck = cache + '/burn_ck.npz'
    st = [dict(np.load(ck)) if os.path.exists(ck) else None]
    accs = list(st[0]['accs']) if st[0] else []

    def run(key, x, la, step, m):  # same moves; results saved so that a killed run resumes
        i = n[0]
        n[0] += 1
        if i < NB[0]:
            if st[0] is not None and i < int(st[0]['i']):
                return (jnp.asarray(st[0]['x']), jnp.asarray(st[0]['la']), jnp.asarray(accs[i]))
            x, la, a = g(key, x, la, step, m)
            accs.append(np.asarray(a))
            if i % 60 == 59 or i == NB[0] - 1:
                np.savez(ck + '.tmp.npz', i=i + 1, x=np.asarray(x), la=np.asarray(la), accs=np.array(accs))
                os.replace(ck + '.tmp.npz', ck)
                print(f'burn {i+1}/{NB[0]} t {time.time()-T0:.0f}', flush=True)
            return x, la, a
        fn = f'{cache}/smp_{i:05d}.npz'
        if os.path.exists(fn):
            d = np.load(fn)
            return jnp.asarray(d['x']), jnp.asarray(d['la']), None
        x, la, a = g(key, x, la, step, m)
        np.savez(fn + '.tmp.npz', x=np.asarray(x), la=np.asarray(la))
        os.replace(fn + '.tmp.npz', fn)
        return x, la, a

    return run


col = CT.collect


def collect(*a, **k):
    inside[0] = True
    jax.jit = jit
    k['chunk'] = 512
    NB[0] = int(np.ceil(k['n_burn'] / 50))
    try:
        return col(*a, **k)
    finally:
        inside[0] = False
        jax.jit = jit0


CT.collect = collect
from qrec_verify import molecule as MO

kp0 = MO.kinetic_paths


def kinetic_paths(parts_for, x, methods, chunk=64, sigma=0.0):
    """the verifier's comparison of two Laplacians, its own functions on its own samples, with one sample per core at a time and every value saved: at 114 electrons
    one sample of the finite differences takes 45 s, and there are 256. PATHS=32 in the environment takes every eighth of them; the result says how many there were.
    The forward Laplacian needs 3 GB per sample at 114 electrons, so only two at a time there"""
    from concurrent.futures import ThreadPoolExecutor

    x, chunk, known = np.asarray(x), 1, {}
    x = x[:: max(1, len(x) // int(os.environ.get('PATHS', len(x))))]
    starts = range(len(x))
    for m in methods:
        f, nt = jit0(parts_for(m)), 2 if c.n >= 80 and m != 'fdpsi' else ND

        def part(job):
            k, i = job
            fn = f'{cache}/paths_{m}_{hashlib.sha256(x[i].tobytes()).hexdigest()[:16]}.npy'
            if not os.path.exists(fn):
                v = np.asarray(f(jax.device_put(jnp.asarray(x[i : i + 1]), jax.devices()[k]))[1])
                np.save(fn + '.tmp.npy', v)
                os.replace(fn + '.tmp.npy', fn)
            return x[i : i + 1].tobytes(), np.load(fn)

        with ThreadPoolExecutor(nt) as pool:  # each thread keeps to one device
            jobs = [[(k, i) for i in starts[k::nt]] for k in range(nt)]
            known[m] = dict(v for l in pool.map(lambda js: [part(j) for j in js], jobs) for v in l)
        print(f'two Laplacians: {m} done, t {time.time()-T0:.0f}', flush=True)
    jax.jit = lambda f, *a, **k: f  # the verifier's function now only looks the values up
    try:
        return kp0(lambda m: lambda y: (None, known[m][np.asarray(y).tobytes()]), x, methods, chunk=chunk, sigma=sigma)
    finally:
        jax.jit = jit0


MO.kinetic_paths = kinetic_paths
T0 = time.time()
few = 4 if c.n < 80 else 1  # samples at once in the generic Laplacian: at 114 electrons one takes more than 2 GB
card = CT.evaluate(inst, M, p, seed=seed, second=second, min_samples=ms[0] if ms else None, max_hours=50, chunk=few, method='fwdlap')
# the generic path of the verifier on recorded samples
cell = CT.cell_from_instance(inst)
el = jit0(orig(type('G', (), {'apply': staticmethod(lambda v, x: f1(v, x))}), p, cell, CT.Ewald.build(cell.A), 'fwdlap'))
some = 8 if 'spin0' in p else max(8, 4 * round(16 * min(1, 26 / c.n) ** 2))  # 64 at 26 electrons; the generic one takes seconds per sample and grows like the cube of the size
k = kept[:: max(1, len(kept) // some)]
x = np.concatenate([a for a, _ in k])
e = np.concatenate([b for _, b in k])
d = np.concatenate([np.asarray(el(x[i : i + few])[0]) for i in range(0, len(x) - few + 1, few)])
print('local energy, ours against the verifier on', len(d), 'samples: largest difference', np.max(abs(d - e[: len(d)])))
card['seed'] = seed
card['variant'] = 'second' if second else 'first'
card['verifier'] = op_verify.VERSION
card['local_energy_note'] = f'hand-written forward Laplacian; differs from the verifier by at most {np.max(abs(d-e[:len(d)])):.2e} Ha on {len(d)} samples'
card['wall_s'] = time.time() - T0
open(out, 'w').write(SC.to_json(card))
print(SC.to_json({k: v for k, v in card.items() if k != 'rows'})[:6000])
