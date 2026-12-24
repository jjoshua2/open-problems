"""python shrink.py STATE.npz OUT.npz [hold]: numbers that only rare places feel are pulled back to zero while log|psi| at the samples stays as it is as far as possible.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys

from train import *

s, inst, p = load(sys.argv[1])
hold = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3
E, x, tau = Engine(inst, p), s['x'], float(s['tau'])
free = np.concatenate([np.arange(w.start, w.stop) for k, w in E.where.items() if k.rstrip('0123456789') in (*HELD, 'e') and k != 'V0'])
kind = np.array([k for k, w in E.where.items() for _ in range(w.start, w.stop)])[free]
X = [x]
for i in range(3):
    X.append(E.sample(p, X[-1], tau, 10, i)[0])
X = np.concatenate(X)
e = E.energy(p, X)[0]
X = X[abs(e - np.median(e)) < 10 * np.median(abs(e - np.median(e)))]
test, X = X[-512:], X[:-512]
f0, t0 = E.run(p, X, 0)[0], E.run(p, test, 0)[0]
for it in range(5):
    f, _, _, O = E.run(p, X, 2)
    O = O[:, free]
    O0, d = O - O.mean(0), (f0 - f) - (f0 - f).mean()
    if it == 0:
        sc = O0.std(0) + 1e-12
        big, held = common(kind, sc)
        r = hold * held * (big / sc) ** 2 + 1e-6
    v = E.flat(p)
    A = O0 / sc
    q = np.linalg.solve(A.T @ A / len(A) + np.diag(r), A.T @ d / len(A) - r * held * sc * v[free]) / sc
    size = (O0 @ q).std()
    v[free] += q * min(1, 1.0 / size) if it < 4 else 0 * q
    p = E.unflat(v, p)
    t = E.run(p, test, 0)[0] - t0
    print(it, 'step %.2f, change of log psi %.3f on fresh samples, largest numbers' % (size, t.std()), {k: float(abs(p[k]).max().round(1)) for k in ('u1', 'cq', 'H1', 'V1', 'W1', 'E1', 'C1', 'A1', 'L1', 'e1')}, flush=True)
np.savez(sys.argv[2], **{**s, **{'p_' + k: np.asarray(v) for k, v in p.items()}, 'x': X[: len(x)]})
