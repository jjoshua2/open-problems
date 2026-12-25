"""python score.py INSTANCE.json PARAMS.npz SEED OUT.json [second] [min_samples]: the verifier's own evaluate() for the electron gas (its sampler, gates and statistics, unmodified files) on a GPU,
with two changes: (1) log|psi| of the sampler and the local energies come from gas.py in double precision, both compared here with state.py and with the verifier's own Laplacian on samples of the
run; (2) finished blocks are saved in OUT.json.blocks, in the form of qmbl-gas-rounds/train/score.py, so that a stopped run resumes (it stops by itself when the time in STOP_AT is over).
PARAMS.npz is what the entry gives (final.py of qmbl-gas-rounds). VERIFIER: folder of the verifier. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.environ.get('VERIFIER', '/home/user/verifier_src')]
import hashlib

import jax
import jax.numpy as jnp
import numpy as np

import op_verify
import state
from devices import room
from gas import Gas, many
from helpers import LATER, over, write
from qrec_verify import continuum as CT
from qrec_verify import score as SC

inst, seed, out = json.load(open(sys.argv[1])), int(sys.argv[3]), sys.argv[4]
second = 'second' in sys.argv
ms = [int(a) for a in sys.argv[5:] if a.isdigit()]
p = {k: np.asarray(v) for k, v in np.load(sys.argv[2]).items()}
T0, f0 = time.time(), state.build(inst)
G = Gas(inst, p, 'float64', 'float64')
n = G.n
if n > 220:  # lists long enough for any arrangement the chains can meet; in smaller cells all pairs
    G = Gas(inst, p, 'float64', 'float64', min(n, int(2.5 * G.range**G.dim) + 16))
elif not G.dense:
    G = Gas(inst, p, 'float64', 'float64', n)
near, far = (int(os.environ.get(k, 0)) or v for k, v in zip(('NEAR', 'FAR'), room(G, jax.devices()[0])))
num, D, rs = G.numbers(p), G.dim, G.rs
# The verifier's own kinetic energies on 256 samples (its gate kinetic_paths): its forward Laplacian carries all n * dim derivatives of every intermediate array of state.py, which no card holds in
# large cells; there its other exact method ('revrev', the one it uses for exported states) does the same with little memory. METHOD: to choose the other one for a test
method = os.environ.get('METHOD') or ('fwdlap' if n <= 70 else 'revrev')
chunk = max(1, (4 if method == 'fwdlap' or n > 220 else 8) >> int(os.environ.get('SHRINK', 0)))


def fast_log(x):
    val, (sign, short, _) = many(G.log, near)(num, x.reshape(-1, n, D) / rs % G.box)
    return sign.astype(jnp.float64), jnp.where(short, jnp.nan, val)  # a list of neighbours that is too short must not pass unnoticed


@jax.jit
def fast_energy(x):
    e, _, _, lap, g2, short = many(G.energy, far)(num, x.reshape(-1, n, D) / rs % G.box)
    e = jnp.where(short, jnp.nan, e)
    return e, -0.5 * (lap + g2) / rs**2, 0.5 * g2 / rs**2


log = jax.jit(lambda x: fast_log(x)[1])
x = (np.random.default_rng(1).random((64, n, D)) * G.cell.box).reshape(64, -1) * rs
own = jax.jit(lambda x: f0(p, x))
a, b = [np.concatenate([np.asarray(v) for v in w]) for w in zip(*(own(jnp.asarray(x[i : i + 4])) for i in range(0, 64, 4)))], jax.jit(fast_log)(jnp.asarray(x))
apart, signs = np.abs(a[1] - np.asarray(b[1])), a[0] == np.asarray(b[0])
print('log psi of gas.py against state.py on 64 random configurations: largest difference %.1e, middle one %.1e, same sign %s' % (apart.max(), np.median(apart), signs.all()), flush=True)
if not (signs & (apart < 1e-6)).mean() > 0.75:  # rounding can be large at single configurations, a wrong function is wrong at all of them
    raise SystemExit('gas.py is not the function of state.py: no run')
print(f'{"all pairs" if G.dense else "lists of %d" % G.slots}, {near} and {far} walkers at once on {jax.devices()[0].device_kind}', flush=True)


class M:
    @staticmethod
    def apply(v, x):
        return fast_log(x) if x.shape[0] >= 16 else f0(v, x)  # the kinetic energies of the gate (one row, or `chunk` of them) come from state.py


cache = out + '.blocks'
os.makedirs(cache, exist_ok=True)
orig, jit0, col = CT.local_energy_parts_fn, jax.jit, CT.collect
inside, cnt, kept, NB, off, spare = [False], [0], [], [None], [], dict(burn=0.0, run=0.0, energy=0.0)


def later(what):  # is there time for one more piece of this kind? They all take the same time
    if over(1.2 * spare[what]):
        print('time is over: the same command goes on from here', flush=True)
        os._exit(LATER)  # past the verifier's own handling of errors


def patched(model, variables, cell, ew, method='fwdlap'):
    if not inside[0]:
        return orig(model, variables, cell, ew, method)

    def g(x):  # called through jax.jit by collect(): made a no-op below
        x = np.asarray(x)
        name = f'{cache}/{cnt[0]:05d}_{hashlib.sha256(x.tobytes()).hexdigest()[:16]}.npz'
        cnt[0] += 1
        if os.path.exists(name):
            d = np.load(name)
            r = d['e'], d['tl'], d['tg']
        else:
            later('energy')
            t = time.time()
            r = [np.asarray(a).ravel() for a in fast_energy(jnp.asarray(x))]
            spare['energy'] = time.time() - t
            write(name, e=r[0], tl=r[1], tg=r[2])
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
    count, ck, t1 = [0], cache + '/burn_ck.npz', [time.time()]
    st = dict(np.load(ck)) if os.path.exists(ck) else None
    accs = list(st['accs']) if st else []

    def run(key, x, la, step, m):  # the same moves; results saved
        i = count[0]
        count[0] += 1
        if i < NB[0]:
            if st is not None and i < int(st['i']):
                return jnp.asarray(st['x']), jnp.asarray(st['la']), jnp.asarray(accs[i])
            t = time.time()
            x, la, a = g(key, x, la, step, m)
            accs.append(np.asarray(a))
            spare['burn'] = time.time() - t
            if time.time() - t1[0] > 60 or i == NB[0] - 1 or over(1.2 * spare['burn']):
                t1[0] = time.time()
                write(ck, i=i + 1, x=np.asarray(x), la=np.asarray(la), accs=np.array(accs))
                print(f'burn {i + 1}/{NB[0]} t {time.time() - T0:.0f}', flush=True)
                later('burn')
            return x, la, a
        name = f'{cache}/smp_{i:05d}.npz'
        if os.path.exists(name):
            d = np.load(name)
            if i % 16 == 0:  # positions recorded by an earlier run must belong to this state
                off.append(np.abs(np.asarray(log(jnp.asarray(d['x']))) - d['la']).max())
                assert off[-1] < 1e-6, off
            return jnp.asarray(d['x']), jnp.asarray(d['la']), None
        later('run')
        t = time.time()
        x, la, a = g(key, x, la, step, m)
        write(name, x=np.asarray(x), la=np.asarray(la))
        spare['run'] = time.time() - t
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
card = CT.evaluate(inst, M, p, seed=seed, second=second, min_samples=ms[0] if ms else None, max_hours=50, chunk=chunk, method=method)
# the verifier's own Laplacian on some of the recorded samples
cell = CT.cell_from_instance(inst)
el = jit0(orig(type('G', (), {'apply': staticmethod(lambda v, x: f0(v, x))}), p, cell, CT.Ewald.build(cell.A), method))
some = max(4, 4 * round(4 * min(1, 26 / n) ** 2))
k = kept[:: max(1, len(kept) // some)][:some]
x, e = np.concatenate([a for a, _ in k]), np.concatenate([b for _, b in k])
d = np.concatenate([np.real(np.asarray(el(jnp.asarray(x[i : i + 4]))[0])) for i in range(0, len(x), 4)])
worst = float(np.max(np.abs(d - e)))
if off:
    print('took positions recorded before; log|psi| of every 16th step against the recorded one: largest difference', max(off))
print('local energy, ours against the verifier on', len(d), 'samples: largest difference', worst)
card |= dict(seed=seed, variant='second' if second else 'first', verifier=op_verify.VERSION, wall_s=time.time() - T0)
card['local_energy_note'] = f'closed-form Laplacian; differs from the verifier by at most {worst:.2e} Ha on {len(d)} samples'
open(out, 'w').write(SC.to_json(card))
print(SC.to_json({k: v for k, v in card.items() if k != 'rows'})[:6000])
