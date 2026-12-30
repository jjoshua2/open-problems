"""python fresh.py STATE.npz OUT.npz [--walkers 256] [--plain 3000] [--drift 400] [--rounds 40] [--seed 31]: chains from uniform random positions beside chains from the stored crystal, equal numbers, strict double.
Random chains first make plain moves of all electrons (the official rule for the step), then both kinds move along the drift and are measured together. Prints order, stuck walkers and the energy of each kind; saves often and resumes.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse

from train import *

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('state'), ap.add_argument('out')
    for k, v in dict(walkers=256, plain=3000, drift=400, rounds=40, seed=31, moves=10).items():
        ap.add_argument('--' + k, type=int, default=v)
    a = ap.parse_args()
    s, inst, p = load(a.state)
    E, W, T0 = Engine(inst, p, 'double'), a.walkers, time.time()
    n, rs, D, c = E.n, E.rs, E.dim, E.cell
    G = p['order'][:, :-1]
    order = lambda x: (abs(np.exp(1j * (x.reshape(len(x), n, D) / rs) @ G.T).sum(1)) ** 2).mean(1) / n**2
    if os.path.exists(a.out):
        z = dict(np.load(a.out))
        x, o, tau, st, done, e, q, l = (z[k] for k in ('x', 'o', 'tau', 'st', 'done', 'e', 'q', 'l'))
        done, e, q, l, tau, st = int(done), list(e), list(q), list(l), float(tau), float(st)
        print('resumed at', done, 'moves,', len(e), 'measurements', flush=True)
    else:
        r = np.random.default_rng(a.seed)
        x = (r.random((W, n, D)) * c.box).reshape(W, -1) * rs
        o = s['x'][np.random.default_rng(a.seed + 1).permutation(len(s['x']))[:W]]
        tau, done, e, q, l = float(s['tau']), 0, [], [], []
        st = 0.3 * (c.box.prod() / len(c.points)) ** (1 / D) / n ** (1 / D) * rs

    def save():
        np.savez(a.out + '.tmp.npz', x=x, o=o, tau=tau, st=st, done=done, e=e, q=q, l=l)
        os.replace(a.out + '.tmp.npz', a.out)

    while done < a.plain:
        x, lx, ac = E.sample(p, x, st**2, 50, a.seed * 1000003 + done, drift=0)
        done += 50
        if done <= 2000:
            st *= np.exp(ac - 0.5)
        if done % 250 == 0:
            ex, lo = E.energy(p, x)[0] / n * 1e6, E.run(p, o, 0)[0]
            v = order(x)
            print('%d plain: order %.3f (stored crystal %.3f), below 0.05 %d of %d, log psi %.1f (%.1f), median E %.2f, step %.4f rs, t %.0f' % (done, v.mean(), order(o).mean(), (v < 0.05).sum(), W, lx.mean(), lo.mean(), np.median(ex), st / rs, time.time() - T0), flush=True)
            save()
    y = np.concatenate([x, o])
    while done < a.plain + a.drift:
        y0 = y
        y, _, ac = E.sample(p, y, tau, 20, a.seed * 1000003 + done)
        y, _, _ = E.sample(p, y, tau / 8, 10, a.seed * 1000033 + done, drift=0)
        done += 20
        tau *= np.exp(ac - 0.6) if done < a.plain + a.drift * 0.6 else 1
        if done % 100 == 0:
            print('%d: acceptance %.2f, not moved %d, order %.3f %.3f, t %.0f' % (done, ac, (abs(y - y0).max(1) == 0).sum(), order(y[:W]).mean(), order(y[W:]).mean(), time.time() - T0), flush=True)
            x, o = y[:W], y[W:]
            save()
    while len(e) < a.rounds:
        y0 = y
        i = len(e)
        y, _, ac = E.sample(p, y, tau, a.moves, a.seed * 2000003 + i)
        y, ll, _ = E.sample(p, y, tau / 8, 8, a.seed * 3000017 + i, drift=0)
        e.append(E.energy(p, y)[0] / n * 1e6), q.append(order(y)), l.append(ll)
        x, o = y[:W], y[W:]
        save()
        if i % 2 == 1:
            m = np.array(e).mean(0)
            f = lambda m: '%.2f +- %.2f' % (m.mean(), m.std(ddof=1) / len(m) ** 0.5)
            print('%d rounds: random %s, stored %s, all %s; order %.3f %.3f; not moved %d; lowest %.0f highest %.0f; t %.0f' % (len(e), f(m[:W]), f(m[W:]), f(m), np.mean(q, 0)[:W].mean(), np.mean(q, 0)[W:].mean(), (abs(y - y0).max(1) == 0).sum(), np.min(e), np.max(e), time.time() - T0), flush=True)
