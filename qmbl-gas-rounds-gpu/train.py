"""python train.py START.npz OUT.npz: the training of qmbl-gas-rounds (train/train.py) on one or several GPUs, with the same rule, options and files.
For a change log|psi| -> log|psi| + sum c_i O_i the energy is E - 2 F.c + c.D.c; D from how far the O_i change in one short move of the walkers. The GPU does the moves, energies and
derivatives in single precision (determinants in double precision) and the sums over the walkers; the step itself is worked out on the host in double precision.
A run that was stopped goes on where it was when the same command is given again (OUT.npz.run.npz, written every `--every` steps and when the time in STOP_AT is over).
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse
import os
import time

import jax
import jax.numpy as jnp
import numpy as np

from devices import Crowd
from gas import Gas
from helpers import LATER, load, over, save, write

HELD = ('H', 'V', 'W', 'E', 'B', 'C', 'A', 'L')


def common(kind, sc, keep=('V0',)):  # rms change of log|psi| by each number, for numbers of the terms with two sums that of the larger ones in its group, and which are held
    out, held = np.array(sc), np.zeros(len(sc))
    for k in set(kind):
        if k.rstrip('0123456789') in HELD:
            j = kind == k
            out[j], held[j] = np.quantile(sc[j], 0.8), k not in keep
    return out, held


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('start')
    ap.add_argument('out')
    ap.add_argument('--iters', type=int, default=60)
    ap.add_argument('--nw', type=int, default=4096, help='walkers on all devices together')
    ap.add_argument('--moves', type=int, default=10, help='moves between two uses of a walker')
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
    ap.add_argument('--push', type=float, default=1.0, help='energy that walkers far too low get, in units of the clipping width above the median')
    ap.add_argument('--hold', type=float, default=1e-4, help='pull towards zero on numbers of terms with two sums, on the common scale of their group: those that only rare places feel would else run away')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--near', type=int, default=0, help='walkers one device takes at once for moves and derivatives, 0: chosen from its memory')
    ap.add_argument('--far', type=int, default=0, help='the same for the local energy')
    ap.add_argument('--slots', type=int, default=0, help='longest list of neighbours, 0: chosen here')
    ap.add_argument('--real', default='float32')
    ap.add_argument('--det', default='float64')
    ap.add_argument('--every', type=int, default=5, help='steps between two writings of OUT')
    a = ap.parse_args()
    s, inst, p = load(a.start)
    g = Gas(inst, p, a.real, a.det, a.slots)
    C, rng, T0 = Crowd(g, a.near, a.far), np.random.default_rng(a.seed), time.time()
    n, rs, N = g.n, g.rs, a.nw
    fix = set(a.fix.split(',')) | (set() if p['wave'][..., -1].any() else {'t'})  # plane waves have no mixing
    free = np.concatenate([np.arange(w.start, w.stop) for k, w in g.where.items() if k not in fix])
    P, seed = len(free), lambda: int(rng.integers(2**62))
    kind = np.array([k for k, w in g.where.items() for _ in range(w.start, w.stop)])[free]
    box = jnp.asarray(g.cell.box, g.real)
    S, D, F, W, avg, navg, log, seen, first = np.zeros((P, P)), np.zeros((P, P)), np.zeros(P), 0.0, 0.0, 0, [], [], 0

    def move(m):
        global x, tau
        x, _, _ = C.walk(num, x, seed(), tau / 8, 1, drift=False)  # moves along the drift never leave a place right next to a zero of psi, plain ones do
        x, _, ac = C.walk(num, x, seed(), tau, m)
        tau *= np.exp(1.5 * (ac - 0.6))
        return ac

    @jax.jit
    def tame(a):  # rows far larger than the others belong to walkers next to a zero of psi; as they are, a single one can turn the whole step
        r = jnp.sqrt((a**2 / ((a**2).mean(0) + 1e-30)).mean(1))
        return a * jnp.minimum(1, 4 * jnp.nanmedian(jnp.where(r > 0, r, jnp.nan)) / jnp.maximum(r, 1e-30))[:, None]

    pick = jax.jit(lambda o: o[:, free])
    centred = jax.jit(lambda o: (o.astype(jnp.float64) - o.mean(0, dtype=jnp.float64)).astype(o.dtype))
    way = jax.jit(lambda x, y: ((lambda d: d - box * jnp.round(d / box))(y - x) ** 2).mean(dtype=jnp.float64) * rs**2)
    what = f'{g.size} numbers, {P} free, {"all pairs" if g.dense else "lists of %d" % g.slots} on {C.count} x {jax.devices()[0].device_kind}, {C.near} and {C.far} walkers at once'

    if os.path.exists(a.out + '.run.npz'):
        z = np.load(a.out + '.run.npz', allow_pickle=True)
        assert z['x'].shape == (N, n * g.dim) and len(z['F']) == P, 'the stopped run had other settings: remove OUT.npz.run.npz'
        p, first, tau, W, navg, avg, S, D, F = g.unflat(z['v'], p), int(z['steps']), float(z['tau']), float(z['W']), int(z['navg']), z['avg'], z['S'], z['D'], z['F']
        x, num, log, rng.bit_generator.state = C.place(z['x']), g.numbers(p), z['log'].tolist(), z['rng'].item()
        print(f'{what}; goes on after step {first - 1}', flush=True)
    else:
        x, tau, num = C.place(np.resize(s['x'], (N, s['x'].shape[1])) / rs), float(s['tau']) / rs**2, g.numbers(p)
        for _ in range(max(1, a.burn // 10)):
            move(10)
        print('%s; burnt in, t %.0f' % (what, time.time() - T0), flush=True)
        if a.stat:
            z = np.load(a.stat)
            power = np.array([0.0 if k in ('c', 'cs', 'cq') or k.rstrip('0123456789') in ('u', 'H', 'V', 'W', 'J', 'N', 'O') else 0.5 for k in kind])  # derivatives by moves grow like sqrt(rs)
            same = {k for k in set(kind) if (z['kind'] == k).sum() == (kind == k).sum()}
            i, j = np.isin(kind, list(same)), np.isin(z['kind'], list(same))
            assert (kind[i] == z['kind'][j]).all()
            f, w0 = (rs / float(z['rs'])) ** power[i], min(float(z['W']), 7.0)
            for M, old, b in ((S, z['S'], 1), (D, z['D'], (float(z['rs']) / rs) ** 2)):
                M[np.ix_(i, i)] = old[np.ix_(j, j)] * f * f[:, None] * b * w0 / float(z['W'])
            W = w0 if i.all() else 0.0
            print('curvature of an earlier run for %d of %d numbers' % (i.sum(), P), flush=True)

    for it in range(first, a.iters):
        t1 = time.time()
        ac = move(a.moves)
        t2 = time.time()
        e = np.asarray(C.energy(num, x)[0])
        t3 = time.time()
        O = pick(C.scores(num, x))
        med = np.median(e)
        w = 10 * np.median(abs(e - med))
        ok = abs(e - med) < w
        ec = np.where(e < med - w, med + a.push * w, np.clip(e, med - w, med + w))  # energies far too low belong to false pockets, where |psi| has a sharp peak: pushed out, not rewarded
        O0 = centred(O)
        seen = [*seen[-5:], np.asarray(O0, float)]
        O0 = tame(O0)
        b = -np.asarray(C.gram(O0, jax.device_put((ec - ec.mean())[:, None], C.split)))[:, 0] / N
        y, _, _ = C.walk(num, x, seed(), tau, 1)
        dO = tame(pick(C.scores(num, y)) - O)
        W = a.memory * W + 1
        S, D, F = a.memory * S + np.asarray(C.gram(O0, O0)) / N, a.memory * D + np.asarray(C.gram(dO, dO)) / N / (2 * float(way(x, y))), a.memory * F + b
        x = y
        sc = np.sqrt(np.diag(S) / W) + 1e-12
        M = D / W / sc / sc[:, None]
        mid, (big_sc, held) = np.median(np.diag(M)), common(kind, sc)
        pull = a.hold * mid * held * (big_sc / sc) ** 2
        M[np.diag_indices(P)] += a.ridge * mid + pull
        f = F / W / sc - pull * sc * g.flat(p)[free]
        V, few, many = np.concatenate(seen) / sc, np.zeros((0, P)), np.zeros(0)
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
        v = g.flat(p)
        v[free] += lr * q
        if not np.isfinite(v).all():
            raise SystemExit(f'step {it}: numbers that are not finite; {a.out} holds the state of an earlier step')
        p = g.unflat(v, p)
        num = g.numbers(p)
        if it >= a.iters * a.settle:
            navg += 1
            avg = avg + (v - avg) / navg
        log.append((e[ok].mean() / n * 1e6, e[ok].std() / np.sqrt(ok.sum()) / n * 1e6))
        t4 = time.time()
        print(
            f'{it} E {log[-1][0]:.2f} +- {log[-1][1]:.2f} off {(~ok).sum()} low {(e < med - w).sum()} sd {e[ok].std() / n * 1e6:.1f} acc {ac:.2f} tau {tau * rs**2:.2f} way {size:.2f} step {lr * size:.3f} most {d.max():.1f} held {len(many)} still {gain / n * 1e6:.2f}'
            f' mix {" ".join("%.2f" % v for v in p["t"])} t {time.time() - T0:.0f} (moves {t2 - t1:.1f} energy {t3 - t2:.1f} rest {t4 - t3:.1f})',
            flush=True,
        )
        late = over(1.2 * (time.time() - t1))  # the next step would not be finished in time
        if it % a.every == a.every - 1 or it == a.iters - 1 or late:
            X = np.asarray(x, float).reshape(N, -1)
            save(a.out, s, g.unflat(avg, p) if navg else p, X * rs, tau * rs**2, log)
            write(a.out + '.stat.npz', S=S.astype(np.float32), D=D.astype(np.float32), W=W, kind=kind, rs=rs)
            write(a.out + '.run.npz', v=v, steps=it + 1, x=X, tau=tau, W=W, S=S, D=D, F=F, avg=avg, navg=navg, log=np.array(log), rng=rng.bit_generator.state)
            if late and it < a.iters - 1:
                print('time is over', flush=True)
                raise SystemExit(LATER)
    if os.path.exists(a.out + '.run.npz'):
        os.remove(a.out + '.run.npz')
