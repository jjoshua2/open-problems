"""Fixed-node energy of N electrons (2D, balanced, square cell, Gamma) with the zeros of a trained 26-electron state.

    ENGINE=<research/fixed-node-26> PARENT26=<research/heg-periodic-fields> NE=<N> python3 run.py <rs> nodes/params-26_<rs>.npz <tau> <walkers> <steps> <seed> [own]

`own` takes the 26-electron state as it is. Without it the functions are carried to N electrons by carry.py, also for N = 26 (a test of the carrying).
Needs the C++ engine of the thread "Plan new physics for new records": fork branch claude/project-thread-g5l0gb, commit 7d2fb3e, research/fixed-node-26.
Trained states: fork branch heg-periodic-fields. Tau in atomic units: 1 at rs 10, 4 at rs 20, 9 at rs 30."""
import os
import sys
import time

sys.path[:0] = [os.environ['ENGINE'], os.path.dirname(os.path.abspath(__file__))]
import carry
import fn

rs, name, tau, walkers, steps, seed = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
own = 'own' in sys.argv[7:]
n = int(os.environ['NE'])
if own:
    state = fn.load(name, rs)
else:
    base, field, node, _ = carry.carry(name, rs, n)
    state = fn.State(rs, base, field, node, 1)
t = time.time()
x, o, acc = state.vmc(fn.start(walkers, seed), seed, 1500, 6, 40, .13 * (26 / n) ** .5)
e = o[:, :, 4]
print('N %d rs %g VMC %.1f +- %.1f spread %.0f acceptance %.2f' % (n, rs, *fn.mean_se(e), e.std(), acc.mean()), flush=True)
x, st = fn.dmc(state, x[:, -1], seed + 2, tau, e.mean() - 100, int(3 * rs ** 2 / tau), steps)
half = len(st) // 2
print('N %d rs %g tau %g walkers %d %s zeros: fixed node %.1f +- %.1f uHa/e, halves %.1f %.1f, acceptance %.4f, %.0f s' % (
    n, rs, tau, walkers, 'own' if own else 'carried', *fn.block(st[:, 0]), st[:half, 0].mean(), st[half:, 0].mean(), st[:, 2].mean(), time.time() - t), flush=True)
