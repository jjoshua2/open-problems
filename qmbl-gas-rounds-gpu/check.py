"""python check.py [name ...] [double] [lists] [mixed] [single] [trace]: the GPU code against the compiled engine of qmbl-gas-rounds (train/, found through GAS_ROUNDS) in double precision: log|psi|,
sign, gradient, derivatives over the numbers, order around the electrons, Laplacian, local energy, in the small cells of its test_engine.py, which have every term with random numbers. double: all pairs;
lists: the same with lists of neighbours; mixed, single: single precision, determinants in double or single; trace: the determinants' part of the Laplacian by the slow way that needs no formulas.
Without a word of these: double, lists, mixed, single. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import os
import sys
import time

sys.path.append(os.path.join(os.environ.get('GAS_ROUNDS', '../qmbl-gas-rounds'), 'train'))
import jax
import jax.numpy as jnp
import numpy as np

import test_engine
from engine import Engine
from gas import Gas

if __name__ == '__main__':
    kinds = dict(double=('float64', 'float64', 0), lists=('float64', 'float64', -1), mixed=('float32', 'float64', 0), single=('float32', 'float32', 0), trace=('float64', 'float64', 0))
    want, names = [k for k in kinds if k in sys.argv[1:]] or list(kinds)[:4], [a for a in sys.argv[1:] if a not in kinds]
    rel = lambda a, b: float(np.abs(np.asarray(a) - np.asarray(b)).max() / (np.abs(np.asarray(b)).max() + 1e-300))
    for name, ins, c, p in test_engine.cases():
        if names and not any(k in name for k in names):
            continue
        rs, D = ins['params']['rs'], c.dim
        x = np.random.default_rng(2).random((3, c.n, D)) * c.box
        E = Engine(ins, p, 'double')
        la, sg, g, o = E.run(p, x.reshape(3, -1) * rs, 2)
        e = E.energy(p, x.reshape(3, -1) * rs)
        for k in want:
            real, det, near = kinds[k]
            t0 = time.time()
            S = Gas(ins, p, real, det, c.n - 1 if near else 0)
            S.closed = S.closed and k != 'trace'
            num, y = S.numbers(p), jnp.asarray(x, S.real)
            text = f'{name} [{k}: {real}, det {det}, {"all pairs" if S.dense else "lists of %d" % S.slots}]:'
            if k != 'trace':
                l, s2, bad, g2 = jax.jit(jax.vmap(S.slope, (None, 0)))(num, y)
                t1 = time.time()
                o2 = jax.jit(jax.vmap(S.scores, (None, 0)))(num, y)[0]
                t2 = time.time()
                worst = max(((rel(o2[:, w], o[:, w]), k) for k, w in S.where.items() if w.stop > w.start), default=(0, ''))
                text += f' log {np.abs(l - la).max():.1e} sign {np.abs(s2 - sg).max():.0f} gradient {rel(np.asarray(g2).reshape(3, -1) / rs, g):.1e} numbers {rel(o2, o):.1e} (worst {worst[1]} {worst[0]:.1e})'
                if k == 'double' and any(S.powers):
                    q = np.asarray(jax.jit(jax.vmap(S.orders, (None, 0)))(num, y))
                    text += f' order {rel(np.stack([q.mean((0, 2)), q.std((0, 2))]), np.stack(E.order(p, x.reshape(3, -1) * rs))):.1e}'
            else:
                t1 = t2 = t0
            e2 = jax.jit(jax.vmap(S.energy, (None, 0)))(num, y)
            print(text, f'Laplacian {rel(e2[3], e[3]):.1e} energy {rel(e2[0], e[0]):.1e}, list too short {bool(np.any(e2[-1]))}; compile and run {t1 - t0:.0f} {t2 - t1:.0f} {time.time() - t2:.0f} s', flush=True)
