"""python refit_law.py STATE.npz OUT.npz [--walkers 1024] [--ridge 1e-3]: the best 12 numbers of the lifts' law and the constant beside them, psi = Phi (c + sum_k q_k X_k), with everything else fixed.
psi is linear in them, so the energies of the states with one number changed give H on the space they span exactly (idea and test: referee notes of the thread "Plan new physics for new records").
Fitted on one half of the walkers and judged on the other, then on all. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse

import scipy.linalg

from train import *

ap = argparse.ArgumentParser()
ap.add_argument('state')
ap.add_argument('out')
ap.add_argument('--walkers', type=int, default=1024)
ap.add_argument('--ridge', type=float, default=1e-3)
a = ap.parse_args()
s, inst, p = load(a.state)
E, T0 = Engine(inst, p, 'double'), time.time()
x = np.resize(s['x'], (a.walkers, s['x'].shape[1]))
for i in range(3):
    x = E.sample(p, x, float(s['tau']), 10, i)[0]
    x = E.sample(p, x, float(s['tau']) / 8, 10, 100 + i, drift=0)[0]
q, K = p['cq'], p['cq'].size
l0, sign0 = E.run(p, x, 0)[:2]
e0 = E.energy(p, x)[0]
psi, H = [np.ones(len(x))], [e0]
for k in range(K):  # psi_k / psi, with one number changed so that the bracket moves by about one tenth
    d = np.zeros(K)
    d[k] = 1.0
    l, sg = E.run({**p, 'cq': q + d.reshape(q.shape)}, x, 0)[:2]
    d /= max(1e-9, 10 * np.median(abs(sg * sign0 * np.exp(l - l0) - 1)))
    r = {**p, 'cq': q + d.reshape(q.shape)}
    l, sg = E.run(r, x, 0)[:2]
    f = sg * sign0 * np.exp(l - l0)
    psi.append((f - 1) / d[k])
    H.append((f * E.energy(r, x)[0] - e0) / d[k])
    print('number %d of %d, t %.0f' % (k + 1, K, time.time() - T0), flush=True)
psi, H = np.array(psi).T, np.array(H).T
# in terms of the constant and the 12 numbers themselves: Phi = psi (1 - sum q_k X_k), X_k = psi_k / psi
q0 = q.ravel()
psi[:, 0] -= psi[:, 1:] @ q0
H[:, 0] -= H[:, 1:] @ q0
np.savez(a.out + '.law.npz', psi=psi, H=H, e0=e0, q0=q0)
now = np.append(1.0, q0)


def solve(w, ridge):
    A, B = psi[w].T @ psi[w] / len(w), psi[w].T @ H[w] / len(w)
    m = now @ B @ now / (now @ A @ now)
    B = B - m * A
    sc = np.sqrt(np.diag(A))
    A, B = A / sc / sc[:, None], (B + B.T) / 2 / sc / sc[:, None]
    v = scipy.linalg.eigh(B, A + ridge * np.eye(len(A)))[1][:, 0] / sc
    return v / v[0]


def energy(v, w):
    f = psi[w] @ v
    return (f * (H[w] @ v)).sum() / (f**2).sum() / E.n * 1e6


ok = np.where(abs(e0 - np.median(e0)) < 20 * np.median(abs(e0 - np.median(e0))))[0]
print('%d of %d walkers used; now %.2f' % (len(ok), len(x), energy(now, ok)))
for ridge in (1e-5, 1e-4, 1e-3, 1e-2, 1e-1):
    rng, gain = np.random.default_rng(0), []
    for _ in range(8):
        w = rng.permutation(ok)
        w = w[: len(w) // 2], w[len(w) // 2 :]
        gain += [energy(now, w[1 - i]) - energy(solve(w[i], ridge), w[1 - i]) for i in (0, 1)]
    v = solve(ok, ridge)
    print('ridge %.0e: gain on the other half %.2f (scatter %.2f), on all fitted %.2f; bracket mean %.2f, largest number %.1f' % (ridge, np.mean(gain), np.std(gain), energy(now, ok) - energy(v, ok), (psi[ok] @ v).mean(), abs(v[1:]).max()), flush=True)
b = psi[ok][:, 1:] @ q0
for t in (0, 0.5, 2, 5, 10, 1e3, -10, -5, -2):
    print('law times %g: gain %.2f' % (t, energy(now, ok) - energy(np.append(1.0, t * q0), ok)))
np.savez(a.out, **{**s, 'x': x, 'p_cq': solve(ok, a.ridge)[1:].reshape(q.shape)})
