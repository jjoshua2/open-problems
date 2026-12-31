"""One or several GPUs: the walkers are split evenly, every device works through its own in pieces that fit into memory, and only sums over all walkers are exchanged.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import functools
import os

import jax
import jax.numpy as jnp
import numpy as np
from jax import lax
from jax.sharding import Mesh, NamedSharding, PartitionSpec

from gas import many

try:
    from jax import shard_map
except ImportError:
    from jax.experimental.shard_map import shard_map


def room(g, device):
    """how many walkers fit into half of the memory of a device at once, for log|psi| with its slopes and for the local energy: powers of two, at most 512 and 256. The working memory of one walker
    is a formula that was fitted to what the compiler reports (cost.py)"""
    try:
        have = device.memory_stats()['bytes_limit']
    except Exception:
        have = 2e9  # a CPU
    have = have / 2 ** int(os.environ.get('SHRINK', 0))  # run_cells.py: what it tries after a lack of memory
    n, N, size = g.n, g.n * g.dim, np.dtype(g.real).itemsize
    sums = g.G * (1 + g.dim) + g.L * len(g.tri[0]) + g.M * (1 + g.dim)
    slope = size * g.rounds / 3 * (n * g.slots * (220 + sums) + 50 * n**2)
    lap = size * (15 * N**2 + 12.5 * (1 + g.dense) * n * g.slots * g.dim * sums) * (1 + any(g.powers))
    lifts = 7 * 2 * g.det.itemsize * g.dim * sum(len(l['a']) * (hi - lo) for l, (lo, hi, _) in zip(g.lift, g.dets)) if g.lift else 0  # gas.lifts_lap
    lap = max(lap, lifts) + (0 if g.closed else 18 * 8 * g.piece * N**2)  # last: gas.trace
    fit = lambda need, most: int(2 ** np.clip(np.floor(np.log2(have / 2 / need)), 0, np.log2(most)))
    return fit(slope, 512), fit(lap, 256)


class Crowd:
    """the walkers x (walkers, n, dim) in units of rs of a cell s (gas.Gas), and what is done with all of them. near, far: how many walkers one device takes at once for log|psi| and its
    slopes, and for the local energy (which needs matrices of (n dim)^2 for each), 0: chosen from the memory of the device. devices: all GPUs unless given"""

    def __init__(s, gas, near=0, far=0, devices=None):
        devices = devices or jax.devices()
        a, b = room(gas, devices[0])
        s.near, s.far = near or a, far or b
        s.mesh, s.count = Mesh(np.array(devices), ('w',)), len(devices)
        s.split, s.same = NamedSharding(s.mesh, PartitionSpec('w')), NamedSharding(s.mesh, PartitionSpec())
        s.compiled(gas)

    def compiled(s, gas):
        s.gas, near, far = gas, s.near, s.far
        rows, all_ = PartitionSpec('w'), PartitionSpec()
        g = gas
        on = lambda f, ins, outs: jax.jit(shard_map(f, mesh=s.mesh, in_specs=ins, out_specs=outs))
        # the numbers of the state are the same on all devices; a derivative over such a value is summed over the devices without being asked, so each device gets a copy that counts as its own
        own = lambda f: lambda num, *a: f(jax.tree.map(lambda v: lax.pcast(v, 'w', to='varying'), num), *a)

        def walk(drift, moves):
            @own
            def f(num, x, key, tau):
                keys = jax.random.split(jax.random.fold_in(key, lax.axis_index('w')), len(x))
                x, l, sg, ok, short = many(lambda num, x, k: g.walk(num, x, k, tau, moves, drift), near)(num, x, keys)
                return x, l, lax.pmean(ok.mean(), 'w'), lax.pmax(short.any().astype(int), 'w')

            return on(f, (all_, rows, all_, all_), (rows, rows, all_, all_))

        s._walk = functools.lru_cache(None)(walk)
        s._energy = on(own(many(g.energy, far)), (all_, rows), rows)
        s._scores = on(own(many(g.scores, near)), (all_, rows), rows)
        s._slope = on(own(many(g.slope, near)), (all_, rows), rows)
        s._value = on(own(many(lambda num, x: (lambda val, t: (val, *t[:2]))(*g.log(num, x)), near)), (all_, rows), rows)
        s._sums = on(own(many(g.sums, near)), (all_, rows), rows)
        s._orders = on(own(many(g.orders, near)), (all_, rows), rows)
        s._gram = on(lambda a, b: lax.psum((a.T @ b).astype(jnp.float64), 'w'), (rows, rows), all_)

    def place(s, x):
        """walkers from the host, put into the box and spread over the devices; their number must be a multiple of the number of devices"""
        assert len(x) % s.count == 0, (len(x), s.count)
        c = s.gas.cell
        return jax.device_put(np.asarray(np.asarray(x, float).reshape(-1, c.n, c.dim) % c.box, s.gas.real), s.split)

    def sure(s, call):
        """the results of call(), whose last one says if a list of neighbours was too short; if so, the same again with longer lists, which stay"""
        while True:
            *out, short = call()
            if not np.any(np.asarray(short)):
                return out
            print(f'an electron has more than {s.gas.slots - 1} others within reach: longer lists from here on', flush=True)
            s.compiled(s.gas.longer())

    def walk(s, num, x, seed, tau, moves, drift=True):
        x, l, ok = s.sure(lambda: s._walk(drift, moves)(num, x, jax.random.key(seed), jnp.asarray(tau, s.gas.real)))
        return x, l, float(ok)

    def energy(s, num, x):
        return s.sure(lambda: s._energy(num, x))

    def scores(s, num, x):
        return s.sure(lambda: s._scores(num, x))[0]

    def value(s, num, x):
        """log|psi|, sign"""
        return s.sure(lambda: s._value(num, x))

    def slope(s, num, x):
        """log|psi|, sign, gradient"""

        def call():
            l, sign, short, g = s._slope(num, x)
            return l, sign, g, short

        return s.sure(call)

    def gram(s, a, b):  # sum over all walkers of a^T b, in double precision
        return s._gram(a, b)
