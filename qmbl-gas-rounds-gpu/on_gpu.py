"""python on_gpu.py PROGRAM.py [its arguments]: runs a program of qmbl-gas-rounds/train (freeze.py, starts.py, own.py, worth.py, gain.py, ...; found through GAS_ROUNDS) with the GPU code in place of
the compiled engine. `Engine` here has the calls of train/engine.py, positions in bohr and numpy arrays on both sides; real='double' gives double precision throughout, otherwise single
precision with determinants in double precision. NEAR, FAR and SLOTS in the environment are --near, --far and --slots of train.py. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TRAIN = os.path.join(os.environ.get('GAS_ROUNDS', os.path.join(HERE, '../qmbl-gas-rounds')), 'train')
sys.path[:0] = [HERE]

import jax
import numpy as np

from devices import Crowd
from gas import Gas
from helpers import complete


class Engine:
    def __init__(s, instance, p, real='float'):
        r = 'float64' if real[0] == 'd' else 'float32'
        env = lambda k, d: int(os.environ.get(k, d))
        g = s.gas = Gas(instance, p, r, 'float64', env('SLOTS', 0))
        s.crowd = Crowd(g, env('NEAR', 0), env('FAR', 0))
        s.instance, s.cell, s.dim, s.n, s.nup, s.rs, s.rounds, s.names, s.where, s.size = instance, g.cell, g.dim, g.n, g.nup, g.rs, g.rounds, g.names, g.where, g.size
        s.flat, s.unflat = g.flat, g.unflat

    def _to(s, x):  # rows are added until every device has the same number, at least one
        x = np.asarray(x, float)
        N = max(1, -(-len(x) // s.crowd.count)) * s.crowd.count
        return s.crowd.place(np.resize(x, (N, x.shape[1])) / s.rs), len(x)

    def run(s, p, x, level=0):
        num, (y, N) = s.gas.numbers(p), s._to(x)
        l, sg, g = s.crowd.slope(num, y) if level else (*s.crowd.value(num, y), None)
        o = np.asarray(s.crowd.scores(num, y), float)[:N] if level > 1 else None
        return np.asarray(l, float)[:N], np.asarray(sg, float)[:N], np.asarray(g, float)[:N].reshape(N, -1) / s.rs if level else None, o

    def energy(s, p, x):
        y, N = s._to(x)
        return [np.asarray(a, float)[:N] for a in s.crowd.energy(s.gas.numbers(p), y)]

    def means(s, p, x):
        y, N = s._to(x)
        o = np.asarray(s.crowd._sums(s.gas.numbers(p), y), float)[:N]
        return o.mean((0, 2)), o.std((0, 2))

    def order(s, p, x):  # mean and spread of the order around each electron in every round
        y, N = s._to(x)
        o = np.asarray(s.crowd._orders(s.gas.numbers(p), y), float)[:N]
        return o.mean((0, 2)), o.std((0, 2))

    def sample(s, p, x, tau, moves, seed, drift=1, cap=None):
        assert cap is None or abs(cap / s.rs - 0.5) < 1e-9
        y, N = s._to(x)
        y, l, ac = s.crowd.walk(s.gas.numbers(p), y, int(seed) % 2**62, tau / s.rs**2, moves, bool(drift))
        x, box = np.asarray(x, float), np.tile(s.cell.box, s.n) * s.rs
        d = np.asarray(y, float)[:N].reshape(N, -1) * s.rs - x
        return x + d - box * np.round(d / box), np.asarray(l, float)[:N], ac  # the walk puts every electron back into the box; train.py there wants to know how far one has moved


if __name__ == '__main__':
    sys.path[:] = [TRAIN] + [a for a in sys.path if os.path.abspath(a or '.') not in (HERE, TRAIN)]  # its own train.py, not the one here
    import engine

    engine.Engine = Engine
    name = sys.argv[1] if os.path.exists(sys.argv[1]) else os.path.join(TRAIN, sys.argv[1])
    print('%s with the GPU code on %d x %s' % (os.path.basename(name), len(jax.devices()), jax.devices()[0].device_kind), flush=True)
    sys.argv = sys.argv[1:]
    runpy.run_path(name, run_name='__main__')
