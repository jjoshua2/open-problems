"""Fixed-node energy of N electrons (2D, balanced, square cell, Gamma) with the zeros of a trained 26-electron state.

    ENGINE=<research/fixed-node-26> PARENT26=<research/heg-periodic-fields> NE=<N> python3 run.py <rs> nodes/params-26_<rs>.npz <tau> <walkers> <steps> <seed> [own|centred]

`own` takes the 26-electron state as it is. Without it the functions are carried to N electrons by carry.py, also for N = 26 (a test of the carrying).
`centred` also resets the constant of the capped three-electron field, a sum over all electrons, to its middle value at 26 electrons. Otherwise it leaves its cap
and the term is lost. The zeros don't change, but the state in front gets better, which lowers the bias from the finite number of walkers.
Needs the C++ engine of the thread "Plan new physics for new records": fork branch claude/project-thread-g5l0gb, commit 7d2fb3e, research/fixed-node-26.
Trained states: fork branch heg-periodic-fields. Tau in atomic units: 1 at rs 10, 4 at rs 20, 9 at rs 30."""
import os
import sys
import time

sys.path[:0] = [os.environ['ENGINE'], os.path.dirname(os.path.abspath(__file__))]
import carry
import fn
import numpy as np

MIDDLE = {10.: .54, 20.: .49, 30.: .84}                          # middle of the field at 26 electrons, own sampling

rs, name, tau, walkers, steps, seed = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
own = 'own' in sys.argv[7:]
n = int(os.environ['NE'])
if own:
    state = fn.load(name, rs)
else:
    base, field, node, _ = carry.carry(name, rs, n)
    state = fn.State(rs, base, field, node, 1)
t = time.time()
move = .13 * (26 / n) ** .5
x = fn.start(walkers, seed)
if 'centred' in sys.argv[7:]:
    y = x[:64]
    for turn in range(5):
        y = state.vmc(y, seed + 100 + turn, 400, 1, 1, move)[0][:, -1]
        argument = (state.copy(f=1e-3 * state.f).val(y)[:, 0] - state.copy(f=0 * state.f).val(y)[:, 0]) / 1e-3
        field = state.f.copy()
        field[40] += MIDDLE[rs] - np.median(argument)
        state = state.copy(f=field)
x, o, acc = state.vmc(x, seed, 1500, 6, 40, move)
e = o[:, :, 4]
print('N %d rs %g VMC %.1f +- %.1f spread %.0f acceptance %.2f' % (n, rs, *fn.mean_se(e), e.std(), acc.mean()), flush=True)
x, st = fn.dmc(state, x[:, -1], seed + 2, tau, e.mean() - 100, int(3 * rs ** 2 / tau), steps)
half = len(st) // 2


def corrected(h):
    """the same average with the growth of the population over the last h steps put back as a weight: removes the bias from the finite number of walkers"""
    grown = np.cumsum(st[:, 1])
    w = np.array([grown[i] - (grown[i - h] if i >= h else 0) for i in range(len(st))])
    w = np.exp(w - w.max())
    e = (w * st[:, 0]).sum() / w.sum()
    return e, fn.block(w * (st[:, 0] - e) / w.mean())[1]


print('N %d rs %g tau %g walkers %d %s zeros: fixed node %.1f +- %.1f uHa/e, halves %.1f %.1f, acceptance %.4f, %.0f s' % (
    n, rs, tau, walkers, 'own' if own else 'carried, centred' if 'centred' in sys.argv[7:] else 'carried', *fn.block(st[:, 0]), st[:half, 0].mean(), st[half:, 0].mean(), st[:, 2].mean(), time.time() - t), flush=True)
print('N %d rs %g growth put back over ' % (n, rs) + ', '.join('%d steps %.1f +- %.1f' % (h, *corrected(h)) for h in (0, 10, 25, 50, 100)), flush=True)
if os.environ.get('TRACE'):
    np.savez(os.environ['TRACE'], st=st, rs=rs, n=n, tau=tau, walkers=walkers, seed=seed)
