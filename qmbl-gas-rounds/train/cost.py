"""python cost.py STATE.npz [--repeat 5]: milliseconds for a value, its gradient, the derivatives over the numbers, a move and a local energy, with and without the second-order terms (`P2`), one thread; process time, so other
programs on the machine count little. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""
import argparse
import time

from train import *

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('--repeat', type=int, default=5)
    ap.add_argument('--walkers', type=int, default=64)
    ap.add_argument('--far', type=float, default=0.0)
    a = ap.parse_args()
    s, inst, p = load(a.state)
    x = s['x'][: a.walkers]
    q = {k: v for k, v in p.items() if k not in ('P2', 'far')}
    P = 0.02 * np.random.default_rng(0).standard_normal((2, 4, 3)) if 'P2' not in p or not p['P2'].size else p['P2']
    new = {**p, 'P2': P} | ({'far': a.far} if a.far else {})
    engines = {'without': (Engine(inst, q), q), 'with': (Engine(inst, new), new)}
    t, tau = {k: np.full((5, a.repeat), np.inf) for k in engines}, float(s['tau'])
    for r in range(a.repeat):
        for k, (E, p1) in engines.items():
            for i, f in enumerate((lambda: E.run(p1, x, 0), lambda: E.run(p1, x, 1), lambda: E.run(p1, x, 2), lambda: E.sample(p1, x, tau, 4, 1), lambda: E.energy(p1, x))):
                t0 = time.process_time()
                f()
                t[k][i, r] = (time.process_time() - t0) / len(x) * 1e3 / (4 if i == 3 else 1)
    lo = {k: np.min(v, 1) for k, v in t.items()}
    for i, name in enumerate(('value', 'value and gradient', 'numbers too', 'move', 'local energy')):
        print('%-20s without %.3f ms, with %.3f ms, ratio %.2f' % (name, lo['without'][i], lo['with'][i], lo['with'][i] / lo['without'][i]))
