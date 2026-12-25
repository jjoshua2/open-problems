"""python precision.py STATE.npz [walkers] [mixed] [single] [double]: the GPU code against the compiled engine (double precision) for a trained state at its own walkers: what single precision does
to log|psi|, its gradient, the derivatives over the numbers and the local energy. mixed: determinants in double precision. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import os
import sys
import time

sys.path.append(os.path.join(os.environ.get('GAS_ROUNDS', '../qmbl-gas-rounds'), 'train'))
import jax
import jax.numpy as jnp
import numpy as np

from engine import Engine
from gas import Gas, many
from helpers import load

if __name__ == '__main__':
    kinds = dict(double=('float64', 'float64'), mixed=('float32', 'float64'), single=('float32', 'float32'))
    s, ins, p = load(sys.argv[1])
    W = next((int(a) for a in sys.argv[2:] if a.isdigit()), 16)
    x = np.asarray(s['x'][:: max(1, len(s['x']) // W)][:W], float)
    E = Engine(ins, p, 'double')
    n, rs = E.n, E.rs
    la, sg, g, o = E.run(p, x, 2)
    e = E.energy(p, x)
    sd = lambda a: a.std(0) + 1e-300
    for k in [k for k in kinds if k in sys.argv[2:]] or ('mixed', 'single'):
        S = Gas(ins, p, *kinds[k])
        num, y = S.numbers(p), jnp.asarray((x / rs).reshape(W, n, -1) % S.cell.box, S.real)
        t0 = time.time()
        l, s2, bad, g2 = jax.jit(many(S.slope, 8))(num, y)
        o2 = np.asarray(jax.jit(many(S.scores, 8))(num, y)[0])
        e2 = [np.asarray(a) for a in jax.jit(many(S.energy, 4))(num, y)]
        u, du = e[0] / n * 1e6, (e2[0] - e[0]) / n * 1e6
        dl = np.asarray(l) - la
        print(
            f'{k}, {"all pairs" if S.dense else "lists of %d" % S.slots}: log|psi| off by {dl.mean():.1e}, spread {dl.std():.1e}; signs agree {bool((np.asarray(s2) == sg).all())}; gradient {np.sqrt((((np.asarray(g2).reshape(W, -1) / rs - g) ** 2).mean() / (g**2).mean())):.1e} of its size;'
            f' derivatives over the numbers: largest error over their spread {np.abs((o2 - o) / sd(o))[:, o.std(0) > 1e-9].max():.1e}; local energy, uHa per electron: off by {du.mean():.4f}, spread {du.std():.4f}, largest {np.abs(du).max():.4f} (its own spread {u.std():.1f}); short {bool(np.any(bad))}; {time.time() - t0:.0f} s',
            flush=True,
        )
