"""python train.py START.npz OUT.npz: Newton steps with the measured curvature of the energy (the rule of qmbl-heg2d-pair-motion/train/newton.py).
For a change log|psi| -> log|psi| + sum c_i O_i the energy is E - 2 F.c + c.D.c; D from how far the O_i change in one short move of the walkers.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse
import json
import os
import time

from engine import *


def load(name):
    s = dict(np.load(name, allow_pickle=True))
    return s, json.loads(str(s['instance'])), {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}


HELD = ('H', 'V', 'W', 'E', 'B', 'C', 'A', 'L', 'cq', 'u')


def common(kind, sc, keep=('V0', 'u0')):  # rms change of log|psi| by each number, for the groups in HELD that of the larger ones in the group, and which are held
    out, held = np.array(sc), np.zeros(len(sc))
    for k in set(kind):
        if k.rstrip('0123456789') in HELD:
            j = kind == k
            out[j], held[j] = np.quantile(sc[j], 0.8), k not in keep
    return out, held


def squeeze(E, x, to):
    """the walkers x with the closest pair of each pushed together along its line to the distance `to` (rs)"""
    m, w = len(x), np.arange(len(x))
    X = x.reshape(m, E.n, E.dim) / E.rs
    d, r2 = E.cell.nearest(X[:, :, None] - X[:, None], np)
    r2[:, np.arange(E.n), np.arange(E.n)] = np.inf
    i, j = np.unravel_index(r2.reshape(m, -1).argmin(1), (E.n, E.n))
    r = np.sqrt(r2[w, i, j])
    s = d[w, i, j] * (1 - np.minimum(to, r) / r)[:, None] / 2
    X[w, i] -= s
    X[w, j] += s
    return X.reshape(m, -1) * E.rs


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('start')
    ap.add_argument('out')
    ap.add_argument('--iters', type=int, default=60)
    ap.add_argument('--nw', type=int, default=2048)
    ap.add_argument('--moves', type=int, default=10, help='moves between two uses of a walker')
    ap.add_argument('--plain', type=int, default=8, help='plain moves after them')
    ap.add_argument('--burn', type=int, default=100)
    ap.add_argument('--share', type=float, default=0.3)
    ap.add_argument('--clip', type=float, default=0.3, help='largest rms change of log|psi| per step')
    ap.add_argument('--memory', type=float, default=0.8)
    ap.add_argument('--most', type=float, default=1.0, help='largest change of log|psi| of any walker per step')
    ap.add_argument('--ridge', type=float, default=1e-3)
    ap.add_argument('--settle', type=float, default=0.5, help='share of the steps before the mean of the numbers begins')
    ap.add_argument('--fix', default='', help='numbers that stay as they are, for example H0,V0')
    ap.add_argument('--quiet', type=int, default=0, help='steps that only collect force and curvature before the numbers change')
    ap.add_argument('--stat', default='', help='OUT.npz.stat.npz of an earlier run, also at another density: its curvature is where this one starts')
    ap.add_argument('--window', type=float, default=10.0, help='energies are cut at this many median deviations; what lies beyond is not trained, so a start that is wrong where two electrons are close needs more')
    ap.add_argument('--guide', type=float, default=0.0, help='samples psi^2 (1 + guide |grad log psi|^2 / its median) and weights back: derivatives and energies diverge at the zeros (1: as in newton.py)')
    ap.add_argument('--fast', type=float, default=0.0, help='weight of the curvature from a move of a hundredth of the time, for fast changes (0.15 in newton.py)')
    ap.add_argument('--push', type=float, default=1.0, help='energy that walkers far too low get, in units of the clipping width above the median')
    ap.add_argument('--hold', type=float, default=1e-4, help='pull towards zero on numbers of terms with two sums, on the common scale of their group: those that only rare places feel would else run away')
    ap.add_argument('--wall', type=float, default=0.0, help='crystals: what it costs (uHa per electron) when log psi of a walker with its closest pair pushed together, relative to the walker as it is, moves by 1 away from the start. No sample says anything about such places; without it a step can open a hole there that catches walkers')
    ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    s, inst, p = load(a.start)
    E, rng, T0 = Engine(inst, p, 'double'), np.random.default_rng(a.seed), time.time()
    n, rs, N = E.n, E.rs, a.nw
    x, tau = np.resize(s['x'], (N, s['x'].shape[1])), float(s['tau'])
    fix = set(a.fix.split(',')) | (set() if p['wave'][..., -1].any() else {'t'})  # plane waves have no mixing
    free = np.concatenate([np.arange(w.start, w.stop) for k, w in E.where.items() if k not in fix])
    if n == E.nup or ('joint' in p and len(p['u0']) == 1):  # no pairs of the second kind: their second-order numbers do nothing
        free = free[(free < E.where['P2'].start + 12) | (free >= E.where['P2'].stop)]
    P = len(free)

    def move(m):
        global x, tau
        x, l, ac = E.sample(p, x, tau, m, rng.integers(2**62), guide=guide)
        x, _, _ = E.sample(p, x, tau / 8, a.plain, rng.integers(2**62), drift=0, guide=guide)  # moves along the drift stay next to a zero of psi (3% of the walkers in the end), 10 to 20 plain ones free nearly all
        tau *= np.exp(1.5 * (ac - 0.6))
        return ac

    guide = 0.0
    for _ in range(max(1, a.burn // 10)):
        move(10)
    if a.guide:
        guide = a.guide / np.median((E.run(p, x, 1)[2] ** 2).sum(1))
        move(10)
        move(10)
    print('%d numbers, %d free; burnt in, t %.0f' % (E.size, P, time.time() - T0), flush=True)
    S, D, F, W = np.zeros((P, P)), np.zeros((P, P)), np.zeros(P), 0.0
    kind = np.array([k for k, w in E.where.items() for _ in range(w.start, w.stop)])[free]
    power = np.array([0.0 if k in ('c', 'cs', 'cq', 'P2', 'tp') or k.rstrip('0123456789') in ('u', 'H', 'V', 'W', 'J', 'N', 'O') else 0.5 for k in kind])  # derivatives by moves grow like sqrt(rs)
    center = np.where(kind == 'u0', E.flat(p)[free], 0.0)
    fresh = []
    if a.stat:
        z = np.load(a.stat)  # the same number has the same kind and place in it; of pair functions, which are longer in larger cells, the same place in the function of the same kind of pair
        place = lambda kind, ch: np.concatenate([(lambda m: [(k, l // (m // ch), l % (m // ch)) if k[0] == 'u' else (k, 0, l) for l in range(m)])(int((kind == k).sum())) for k in dict.fromkeys(kind.tolist())]).tolist()
        old = {tuple(v): l for l, v in enumerate(place(z['kind'], len(p['u0'])))}
        now = [old.get(tuple(v), -1) for v in place(kind, len(p['u0']))]
        i = np.array([l for l, v in enumerate(now) if v >= 0])
        j = np.array([v for v in now if v >= 0])
        grow = np.array([0.0 if k in ('c', 'cs', 'b', 'bs') else 0.5 for k in kind])  # sums over all electrons
        g = (rs / float(z['rs'])) ** power[i] * (n / float(z['n'] if 'n' in z else n)) ** grow[i]
        w0 = min(float(z['W']), 7.0)
        for M, was, f in ((S, z['S'], 1), (D, z['D'], (float(z['rs']) / rs) ** 2)):
            M[np.ix_(i, i)] = was[np.ix_(j, j)] * g * g[:, None] * f * w0 / float(z['W'])
        W = w0
        fresh = np.setdiff1d(np.arange(P), i)
        print('curvature of an earlier run for %d of %d numbers' % (len(i), P), flush=True)
    avg, navg, log, seen, wall, p0 = 0.0, 0, [], [], [], p

    def tame(a):  # rows far larger than the others belong to walkers next to a zero of psi; as they are, a single one can turn the whole step
        r = np.sqrt((a**2 / ((a**2).mean(0) + 1e-300)).mean(1))
        return a * np.minimum(1, 4 * np.median(r[r > 0]) / np.maximum(r, 1e-300))[:, None]

    for it in range(a.iters):
        t1 = time.time()
        ac = move(a.moves)
        t2 = time.time()
        e, _, _, l2, g2 = E.energy(p, x)
        weigh = lambda g2: 1 / (1 + guide * g2 / rs**2)
        wt = weigh(g2)
        wt /= wt.mean()  # weights that undo the guide
        t3 = time.time()
        O = E.run(p, x, 2)[3][:, free]
        med = np.median(e)
        w = a.window * np.median(abs(e - med))
        ok = abs(e - med) < w
        trap = (e < med - w) & (l2 + g2 > 0.1 * g2)  # a false pocket: |psi| itself is curved upwards along steep slopes. Next to a true zero, where the energy is far off as well, it is nearly linear and the sum small
        ec = np.where(trap, med + a.push * w, np.clip(e, med - w, med + w))  # pushed out, not rewarded
        O0 = O - wt @ O / N
        seen = [*seen[-5:], O0]
        O0 = tame(O0 * np.sqrt(wt)[:, None])
        g = -(np.sqrt(wt) * (ec - wt @ ec / N)) @ O0 / N
        moved = []
        for t in (tau, tau / 100) if a.fast else (tau,):
            y, _, _ = E.sample(p, x, t, 1, rng.integers(2**62), guide=guide)
            _, _, gy, Oy = E.run(p, y, 2)
            u = np.sqrt(wt * weigh((gy**2).sum(1) * rs**2) / weigh(g2).mean()) if guide else wt
            moved.append((tame((Oy[:, free] - O) * np.sqrt(u)[:, None]), (y - x) ** 2, y))
        dO, dd, y = moved[0]
        if a.fast:  # changes of high energy, which a full move cannot tell from 1 / its time
            dO = np.concatenate([dO, moved[1][0] * np.sqrt(a.fast * dd.mean() / moved[1][1].mean())])
        if len(fresh):  # numbers without earlier curvature start with the present one
            S[np.ix_(fresh, fresh)], D[np.ix_(fresh, fresh)] = W * O0[:, fresh].T @ O0[:, fresh] / N, W * dO[:, fresh].T @ dO[:, fresh] / N / (2 * dd.mean())
            fresh = []
        W = a.memory * W + 1
        S, D, F = a.memory * S + O0.T @ O0 / N, a.memory * D + dO.T @ dO / N / (2 * dd.mean()), a.memory * F + g
        x0, x = x, y
        sc = np.sqrt(np.diag(S) / W) + 1e-12
        M = D / W / sc / sc[:, None]
        mid, (big_sc, held) = np.median(np.diag(M)), common(kind, sc)
        pull = a.hold * mid * np.maximum(held, kind == 'u0') * (big_sc / sc) ** 2  # the first pair function is held where it started
        M[np.diag_indices(P)] += a.ridge * mid + pull
        f = F / W / sc - pull * sc * (E.flat(p)[free] - center)
        if a.wall:
            k = rng.choice(N, 64, replace=False)
            z = squeeze(E, x0[k], rng.uniform(0.1, 0.8, 64))
            l1, _, _, o1 = E.run(p, z, 2)
            rise = l1 - E.run(p, x0[k], 0)[0] - E.run(p0, z, 0)[0] + E.run(p0, x0[k], 0)[0]
            wall = [*wall[-4:], [o1[:, free] - O[k], rise]]
            R, cost = np.concatenate([v for v, _ in wall]) / sc, a.wall * 1e-6 * n / sum(len(v) for v, _ in wall)
            M += cost * R.T @ R
            f -= cost * R.T @ np.concatenate([v for _, v in wall])
        V, few, many = np.concatenate([*seen, *(v for v, _ in wall)]) / sc, np.zeros((0, P)), np.zeros(0)
        kap = np.median(np.diag(M)) / N
        for _ in range(12):  # log|psi| of no walker may change by more than `most`: numbers that only a few walkers feel (pairs very close together) would else run away
            q = np.linalg.solve(M + (few * many[:, None]).T @ few * kap, f)
            size = np.sqrt((q / sc) @ S @ (q / sc) / W)
            lr = min(a.share * W * (1 - a.memory), a.clip / size) * (it >= a.quiet)  # the first steps rest on few samples
            d = abs(V @ q) * lr
            if d.max() < 1.3 * a.most:
                break
            big = d > a.most
            weight = np.zeros(len(V)) if not len(many) else weight
            weight = np.where(big, np.maximum(weight, 1) * d / a.most, weight)
            few, many = V[weight > 0], weight[weight > 0]
        q = q / sc
        gain = f @ (q * sc)
        F = F - lr * D @ q
        wall = [[v, u + lr * v @ q] for v, u in wall]
        v = E.flat(p)
        v[free] += lr * q
        p = E.unflat(v, p)
        if it >= a.iters * a.settle:
            navg += 1
            avg = avg + (v - avg) / navg
        m = wt * ok / (wt * ok).sum()
        log.append((m @ e / n * 1e6, np.sqrt(m**2 @ (e - m @ e) ** 2) / n * 1e6))
        t4 = time.time()
        print(
            f'{it} E {log[-1][0]:.2f} +- {log[-1][1]:.2f} off {(~ok).sum()} trap {trap.sum()} sd {np.sqrt(m @ (e - m @ e) ** 2) / n * 1e6:.1f} acc {ac:.2f} tau {tau:.2f} way {size:.2f} step {lr * size:.3f} most {d.max():.1f} held {len(many)} still {gain / n * 1e6:.2f}'
            + (f' wall {np.concatenate([u for _, u in wall]).mean():.2f} {np.abs(np.concatenate([u for _, u in wall])).max():.1f}' if wall else '')
            + f' mix {" ".join("%.2f" % v for v in p["t"])} t {time.time() - T0:.0f} (moves {t2 - t1:.1f} energy {t3 - t2:.1f} rest {t4 - t3:.1f})',
            flush=True,
        )
        last = E.unflat(avg, p) if navg else p
        if it % 4 == 3 or it == a.iters - 1:
            np.savez(a.out + '.tmp.npz', instance=s['instance'], **({'site': s['site']} if 'site' in s else {}), x=E.sample(p, x, tau, 10, it)[0] if guide else x, tau=tau, log=np.array(log), **{'p_' + k: np.asarray(b) for k, b in last.items()})
            os.replace(a.out + '.tmp.npz', a.out)
            np.savez(a.out + '.stat.npz', S=S.astype(np.float32), D=D.astype(np.float32), W=W, kind=kind, rs=rs, n=n)
