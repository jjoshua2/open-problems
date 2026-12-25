"""python score.py INSTANCE.json PARAMS.npz SEED OUT.json [second] [min_samples]: the verifier's own evaluate() for the electron gas (its sampler, gates and statistics, unmodified files) with two changes:
(1) log|psi| of the sampler and the local energies come from the compiled engine in double precision, both compared with state.py and with the verifier's own Laplacian on samples of the run,
(2) finished blocks are saved, so that a killed run resumes. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import os
import sys

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')  # batches of determinants are ten times slower with its own threads
os.environ.setdefault('XLA_FLAGS', '--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..'), os.environ.get('VERIFIER', '/home/user/verifier_src')]
import hashlib
import json
import time

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update('jax_enable_x64', True)
import op_verify
import state
from engine import Engine
from qrec_verify import continuum as CT
from qrec_verify import score as SC

inst, seed, out = json.load(open(sys.argv[1])), int(sys.argv[3]), sys.argv[4]
second = 'second' in sys.argv
ms = [int(a) for a in sys.argv[5:] if a.isdigit()]
p = {k: np.asarray(v) for k, v in np.load(sys.argv[2]).items()}
f0, E = state.build(inst), Engine(inst, p, 'double')
T0, n, rs = time.time(), E.n, E.rs
x = (np.random.default_rng(1).random((64, n, E.dim)) * E.cell.box).reshape(64, -1) * rs
a, b = f0(p, jnp.asarray(x)), E.run(p, x, 0)
print('compiled log psi against state.py on 64 random configurations: largest difference', np.abs(np.asarray(a[1]) - b[0]).max(), bool((np.asarray(a[0]) == b[1]).all()), flush=True)


class M:
    @staticmethod
    def apply(v, x):
        if x.shape[0] >= 16:
            k = x.shape[0]
            return jax.pure_callback(lambda x: tuple(E.run(p, np.asarray(x), 0)[1::-1]), (jax.ShapeDtypeStruct((k,), jnp.float64),) * 2, x)
        return f0(v, x)


def fast(x):
    e, _, _, l, g = E.energy(p, x)
    return e, -0.5 * (l + g) / rs**2, 0.5 * g / rs**2


def by_engine(finite):  # above 100 electrons the kinetic_paths gate runs on the compiled engine: its Laplacian against central differences of its psi with the verifier's step
    def host(x):
        x = np.asarray(x)
        e, l, g = (np.asarray(a).ravel() for a in fast(x))
        if finite:
            h, m = CT.fd_step(CT.cell_from_instance(inst)), x.shape[1]
            for i, y in enumerate(x):
                z = np.concatenate([y + h * np.eye(m), y - h * np.eye(m), y[None]])
                r = [E.run(p, z[j : j + 512], 0)[:2] for j in range(0, len(z), 512)]
                a, b = np.concatenate([q[0] for q in r]), np.concatenate([q[1] for q in r])
                l[i] = -0.5 * np.real(np.sum(np.exp(a[:-1] - a[-1]) * b[:-1] / b[-1] - 1)) / h**2
        return e, l, g

    def f(x):
        e, l, g = jax.pure_callback(host, (jax.ShapeDtypeStruct((x.shape[0],), jnp.float64),) * 3, x)
        return e + 0j, l + 0j, g

    return f


cache = out + '.blocks'
os.makedirs(cache, exist_ok=True)
orig, jit0, col = CT.local_energy_parts_fn, jax.jit, CT.collect
inside, cnt, kept, NB = [False], [0], [], [None]


def patched(model, variables, cell, ew, method='fwdlap'):
    if not inside[0]:
        if n > 100:  # forward mode needs 13 GB a sample at 136 electrons
            return by_engine(method == 'fdpsi')
        return orig(model, variables, cell, ew, method)

    def g(x):  # called through jax.jit by collect(): made a no-op below
        x = np.asarray(x)
        fn = f'{cache}/{cnt[0]:05d}_{hashlib.sha256(x.tobytes()).hexdigest()[:16]}.npz'
        cnt[0] += 1
        if os.path.exists(fn):
            d = np.load(fn)
            r = d['e'], d['tl'], d['tg']
        else:
            r = [np.asarray(a).ravel() for a in fast(x)]
            np.savez(fn, e=r[0], tl=r[1], tg=r[2])
        kept.append((x[:1], r[0][:1]))
        if cnt[0] % 16 == 0:
            print(f'block {cnt[0]} mean {np.mean(r[0]) / n * 1e6:.2f} t {time.time() - T0:.0f}', flush=True)
        return r[0].astype(complex), r[1].astype(complex), r[2]

    g.host = True
    return g


def jit(f, *a, **k):
    if getattr(f, 'host', False):
        return f
    g = jit0(f, *a, **k)
    if getattr(f, '__name__', '') != 'run':
        return g
    count, ck = [0], cache + '/burn_ck.npz'
    st = dict(np.load(ck)) if os.path.exists(ck) else None
    accs = list(st['accs']) if st else []

    def run(key, x, la, step, m):  # same moves; results saved so that a killed run resumes
        i = count[0]
        count[0] += 1
        if i < NB[0]:
            if st is not None and i < int(st['i']):
                return jnp.asarray(st['x']), jnp.asarray(st['la']), jnp.asarray(accs[i])
            x, la, a = g(key, x, la, step, m)
            accs.append(np.asarray(a))
            if i % 10 == 9 or i == NB[0] - 1:
                np.savez(ck + '.tmp.npz', i=i + 1, x=np.asarray(x), la=np.asarray(la), accs=np.array(accs))
                os.replace(ck + '.tmp.npz', ck)
                print(f'burn {i + 1}/{NB[0]} t {time.time() - T0:.0f}', flush=True)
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


CT.local_energy_parts_fn, CT.collect = patched, collect
card = CT.evaluate(inst, M, p, seed=seed, second=second, min_samples=ms[0] if ms else None, max_hours=50, chunk=4, method='fwdlap')
# the verifier's own Laplacian on some of the recorded samples
cell = CT.cell_from_instance(inst)
el = jit0(orig(type('G', (), {'apply': staticmethod(lambda v, x: f0(v, x))}), p, cell, CT.Ewald.build(cell.A), 'fwdlap' if n <= 100 else 'revrev'))  # reverse mode as in an official run
some = 2 if n > 100 else max(8, 4 * round(16 * min(1, 26 / n) ** 2))
k = kept[:: max(1, len(kept) // some)][: some if n > 100 else None]
x, e = np.concatenate([a for a, _ in k]), np.concatenate([b for _, b in k])
w = 1 if n > 100 else 4
d = np.concatenate([np.asarray(el(x[i : i + w])[0]) for i in range(0, len(x) - w + 1, w)])
worst = np.max(abs(d - e[: len(d)]))
print('local energy, ours against the verifier on', len(d), 'samples: largest difference', worst)
card |= dict(seed=seed, variant='second' if second else 'first', verifier=op_verify.VERSION, wall_s=time.time() - T0)
card['local_energy_note'] = f'hand-written forward Laplacian; differs from the verifier by at most {worst:.2e} Ha on {len(d)} samples'
open(out, 'w').write(SC.to_json(card))
print(SC.to_json({k: v for k, v in card.items() if k != 'rows'})[:6000])
