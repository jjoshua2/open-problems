"""python worth.py STATE.npz SAMPLES [GROUP ...]: what the groups of numbers of a trained state are worth, uHa per electron.
Around its minimum the energy is E + c.D.c, D measured as in training. Without the numbers a, and with all others adapted again, it is higher by a.[(D^-1)_aa]^-1.a; also without adapting: a.D_aa.a.
A group: names of numbers joined by commas, f:1 for the second power of the order, u for all rounds. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys

from train import *

if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    p = complete(p)
    E, N = Engine(inst, p), int(sys.argv[2])
    x, tau = s['x'], float(s['tau'])
    D, S, seen, e = 0.0, 0.0, 0, []
    for i in range(int(np.ceil(N / len(x)))):
        x, _, _ = E.sample(p, x, tau, 12, 700 + i)
        y, _, _ = E.sample(p, x, tau, 1, 9700 + i)
        o = E.run(p, x, 2)[3]
        d = E.run(p, y, 2)[3] - o
        D, S, seen = D + d.T @ d / (2 * ((y - x) ** 2).mean()), S + (o - o.mean(0)).T @ (o - o.mean(0)), seen + len(x)
        e.append(E.energy(p, x)[0] / E.n * 1e6)
    e = np.concatenate(e)
    D, S, c = D / seen / E.n * 1e6, S / seen, E.flat(p)
    print('samples', seen, 'E %.2f +- %.2f sd %.1f' % (e.mean(), e.std() / len(e) ** 0.5, e.std()))
    sc = np.sqrt(np.diag(D)) + 1e-300
    w, v = np.linalg.eigh(D / sc / sc[:, None])
    ok = w > 1e-7 * w.max()
    I = (v[:, ok] / w[ok]) @ v[:, ok].T / sc / sc[:, None]  # inverse
    name = {}
    for k, w_ in E.where.items():
        shape = np.shape(p[k])
        for j, i in enumerate(range(w_.start, w_.stop)):
            name[i] = (k, j % 3 if k in 'fm' else j, j // (3 * shape[1]) if k in 'fm' and shape[1] else 0)
    groups = sys.argv[3:] or 't c b f m f,m f:0,m:0 f:1,m:1 f:2,m:2 f@0 f@1 f@2 f@3 m@0 m@1 m@2 u H V W e E B C A L C,A,L H,V,W u0 u1 u2 H2,V2,W2 e2,E2,B2,C2,A2,L2'.split()
    for g in groups:
        a = []
        for q in g.split(','):
            key, power, rnd = q.split('@')[0].split(':')[0], q.split(':')[1] if ':' in q else None, q.split('@')[1] if '@' in q else None
            a += [i for i, (k, j, r) in name.items() if (k == key or k.rstrip('0123456789') == key) and (power is None or j == int(power)) and (rnd is None or r == int(rnd))]
        a = np.array(a, int)
        if not len(a):
            continue
        q = np.linalg.pinv(I[np.ix_(a, a)], rcond=1e-9, hermitian=True)
        cut = D[np.ix_(a, a)]
        print('%-24s %3d numbers: worth %7.2f with the others adapted, %9.2f without; change of log psi %.2f' % (g, len(a), c[a] @ q @ c[a], c[a] @ cut @ c[a], np.sqrt(c[a] @ S[np.ix_(a, a)] @ c[a])), flush=True)
