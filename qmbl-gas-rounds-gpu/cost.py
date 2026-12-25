"""What one evaluation costs per walker, as the compiler counts it (nothing is run; the counts of the CPU compiler, those of a GPU differ somewhat because it fuses other loops):
python cost.py STATE.npz [walkers] [time]: operations, memory traffic and working memory of a trained state. time: also runs each function on the stored walkers, `walkers` at once, and prints the
    time per walker (and the processor time, which on a CPU that others use too is the better number).
python cost.py INSTANCE.json [walkers] [liquid] [rounds=4] [order=2] [span=3.5] [lifts] [second]: the same for a state of the usual size (all numbers zero) in any cell, without a trained state; GAS_ROUNDS.
The compiler counts what is inside a loop once, however often the loop runs. So the local energy, which takes the electrons in pieces where there are lists of neighbours, is counted a second time
without pieces (only its memory comes from the function that is really used), and what is added into the big matrix there is counted by hand. log, slope, scores, energy: only these functions.
The last line of each table is for `estimate.py`. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import json
import os
import sys
import time

import jax
import jax.numpy as jnp
import numpy as np

from devices import room
from gas import Gas
from helpers import load, switched
from state import LIFT_B, LIFT_S, STEP, Cell


def usual(inst, liquid=False, rounds=3, order=0, span=0.0, lifts=False, second=False):
    """a state as start.py and carry.py of qmbl-gas-rounds make it, all numbers zero"""
    sys.path.append(os.path.join(os.environ.get('GAS_ROUNDS', '../qmbl-gas-rounds'), 'train'))
    from engine import orbitals
    from start import empty, lattice_of

    q = inst['params']
    ups, downs = int(q['N_up']), int(q['N_dn'])
    c, kinds = Cell(inst['lattice'], ups + downs), 1 + (downs > 0)
    p = empty(kinds, int(np.ceil(c.rc / STEP)) + 1, 5 * kinds, 3 * kinds, rounds)
    p |= dict(t=np.zeros(3), c=np.zeros(4), b=np.zeros(4), first=np.array(2), top=np.tile([2.0, 1.0], (rounds, 1)), reach=np.array(min(c.rc, 3.52 if c.dim == 3 else 7.36)))
    if liquid:
        w = [orbitals(c, m) for m in (ups, downs) if m]
        most = max(map(len, w))
        p['wave'] = np.stack([np.concatenate([v, np.zeros((most - len(v), *v.shape[1:]))]) for v in w])
    else:
        lattice, site, down, extra, _ = lattice_of(inst)
        p |= dict(lattice=lattice, down=down, wave=np.stack([orbitals(c, len(X) + (0 if extra is None else len(extra[i])), lattice, X[0], None if extra is None else extra[i]) for i, X in enumerate(site)]))
    if order:
        p |= switched(p, order, min(span, c.rc))
    if lifts:
        p['cq'] = np.zeros((len(LIFT_B), len(LIFT_S)))
    if second:  # needs the state.py that knows this term
        p['P2'] = np.zeros((2, 4, 3))
    return p


def table(inst, p, W=4, slots=0, what=('log', 'slope', 'scores', 'energy'), x=None, real='float32'):
    S = Gas(inst, p, real, real, slots)
    num, y, out = S.numbers(p), jax.ShapeDtypeStruct((W, S.n, S.dim), S.real), {}
    compiled = lambda S, k: jax.jit(jax.vmap(getattr(S, k), (None, 0))).lower(num, y).compile()
    print(f'{S.n} electrons, {S.dim} dimensions, {S.size} numbers, {S.rounds} rounds, {"all pairs" if S.dense else "lists of %d" % S.slots}; per walker, {real}, {W} at once on {jax.devices()[0].device_kind}:', flush=True)
    for k in what:
        f, by_hand = compiled(S, k), 0.0
        c, m = f.cost_analysis(), f.memory_analysis()
        if k == 'energy' and not (S.dense and S.closed):  # without loops
            c = compiled(Gas(inst, p, real, real, S.slots, piece=S.n * S.dim), k).cost_analysis()
            by_hand = 0.0 if S.dense else 3 * S.rounds * S.n * (S.slots * S.dim) ** 2 * np.dtype(real).itemsize  # each number read, added and written
        c = c[0] if isinstance(c, list) else c
        out[k] = [c.get('flops', 0) / W / 1e9, (c.get('bytes accessed', 0) / W + by_hand) / 1e9, m.temp_size_in_bytes / W / 1e6]
        text = '  %-7s %8.3f GFlop, %8.3f GB read and written, %8.1f MB working memory' % (k, *out[k])
        if x is not None:
            z = jnp.asarray((np.resize(x, (W, x.shape[1])) / S.rs).reshape(W, S.n, S.dim) % S.cell.box, S.real)
            jax.block_until_ready(f(num, z))
            t, u, n = time.perf_counter(), time.process_time(), 0
            while time.perf_counter() - t < 3:
                jax.block_until_ready(f(num, z))
                n += W
            text += f'; {(time.perf_counter() - t) / n * 1e3:.3f} ms ({(time.process_time() - u) / n * 1e3:.3f} ms of processor time)'
        print(text, flush=True)
    print('json', json.dumps(dict(n=S.n, dim=S.dim, size=S.size, rounds=S.rounds, slots=S.slots, sums=S.G * (1 + S.dim) + S.L * len(S.tri[0]) + S.M * (1 + S.dim), dets=[b - a for a, b, _ in S.dets], order=max(S.powers), lifts=bool(S.lift), room=room(S, jax.devices()[0]), **out)), flush=True)


if __name__ == '__main__':
    words, every = sys.argv[2:], ('log', 'slope', 'scores', 'energy')
    W, what = next((int(a) for a in words if a.isdigit()), 4), [k for k in every if k in words] or every
    if sys.argv[1].endswith('.json'):
        inst, o = json.load(open(sys.argv[1])), dict(a.split('=') for a in words if '=' in a)
        table(inst, usual(inst, 'liquid' in words, int(o.get('rounds', 3)), int(o.get('order', 0)), float(o.get('span', 0)), 'lifts' in words, 'second' in words), W, what=what)
    else:
        s, inst, p = load(sys.argv[1])
        table(inst, p, W, what=what, x=s['x'] if 'time' in words else None)
