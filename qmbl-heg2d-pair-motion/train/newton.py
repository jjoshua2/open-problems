"""Newton steps with the measured curvature of the energy, for a state that stochastic reconfiguration (vmc.py) has brought near its minimum.
usage: newton.py FROM.npz OUT.npz --iters 40; continues from OUT.npz if it exists. Training files as in vmc.py; "avg" is the mean over the second half of the steps

Why: a change of the state with excitation energy w relaxes over 1 / (time step x w) steps of stochastic reconfiguration. At low density turning the total spin costs
next to nothing, so states keep a mixture of wrong spins, worth several uHa per electron, that ordinary training hardly sees.

For a change log|psi| -> log|psi| + sum_i c_i O_i:   E(c) = E - 2 F.c + c.D.c,   F = -<(O - <O>) (E_L - E)>,   D = <O (H - E) O>.
D comes from one more move of every walker: a walk of time t that keeps |psi|^2 forgets a change as exp(-w t), so <dO dO'> / (2 t) is D for slow changes and never more
than 2 <O O'> / t. The zeros, where O diverges, do no harm. The force remembers earlier samples: after a step c it is F - D c in the same model."""

import argparse
from vmc import *

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('start')
    ap.add_argument('out')
    ap.add_argument('--iters', type=int, default=40)
    ap.add_argument('--nw', type=int, default=2048)
    ap.add_argument('--nst', type=int, default=12, help='moves between two uses of a walker')
    ap.add_argument('--share', type=float, default=0.5, help='share of the way to the predicted minimum per step')
    ap.add_argument('--clip', type=float, default=0.2, help='largest rms change of log|psi| per step')
    ap.add_argument('--mu', type=float, default=0.9, help='memory of the force')
    ap.add_argument('--memory', type=float, default=0.95, help='memory of the overlaps and curvatures')
    ap.add_argument('--warm', type=int, default=10, help='batches before the first step')
    ap.add_argument('--soft', type=float, default=0.25, help='lowest excitation energy believed, in units of the lowest kinetic energy of a wave')
    ap.add_argument('--damp', type=float, default=1e-3, help='a step that must be cut again and again means that directions which hardly change psi get large numbers: start with 0.03 then')
    ap.add_argument(
        '--adapt', type=float, default=0.0, help='above 0: --damp is only the start. It doubles when a step had to be cut because log|psi| did not follow the linear model, and shrinks by this share otherwise, down to 1e-3'
    )
    ap.add_argument('--floor', type=float, default=0.2, help='numbers whose derivative varies less than this move less')
    ap.add_argument(
        '--guide', type=float, default=1.0, help='samples |psi|^2 (1 + guide |grad ln|psi||^2 / its median) and weights back: O and E_L diverge at the zeros'
    )
    ap.add_argument('--fast', type=float, default=0.15, help='weight of the curvature from a move of a hundredth of the time, added to that of a full move')
    ap.add_argument(
        '--window', type=float, default=0.0, help='0: energies count up to 5 mean deviations from the median, and walkers far off get a high energy, so that they leave false pockets. Else energies count up to this many median deviations on both sides (50 for a start that is wrong where two electrons are close: the first rule hides that and makes it worse)'
    )
    ap.add_argument('--tame', type=float, default=0.0, help='samples whose derivatives are together this many times larger than typical (4) are scaled down to it, 0: none')
    ap.add_argument('--fromavg', type=int, default=1)
    ap.add_argument('--guard', type=float, default=3.0, help='go back when the mean energy of six steps is this many standard errors above the best; 0: never')
    ap.add_argument('--burn', type=int, default=60)
    ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    T0, f = time.time(), a.out
    s = dict(np.load(f if os.path.exists(f) else a.start, allow_pickle=True))
    go_on = 'F' in s
    kw = json.loads(str(s['cfg']))
    c = make_cfg(**kw)
    p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
    keys = [str(k) for k in s['keys']]
    if a.fromavg and not go_on:
        p = unflat(s['avg'], p, keys)
    E, P, N, box = Engine(c, p), flat(p, keys).size, a.nw, c.L * c.rs
    cap2, unit = 25 * (5 / c.rs) ** 1.55, (2 * np.pi / c.L) ** 2 / (2 * c.rs**2)
    rng = np.random.default_rng([a.seed, int(s['it']) if go_on else 0])
    x, mc = s['x'], float(s['mc'])
    if len(x) < N:
        x = np.concatenate([x] * int(np.ceil(N / len(x))))
    x = x[:N]
    S, D, F, W = np.zeros((P, P), np.float32), np.zeros((P, P), np.float32), np.zeros(P), [0.0, 0.0]
    gain, it0, avg, navg = 0.0, 0, flat(p, keys), 0
    if go_on:
        F, gain, it0, avg, navg = s['F'], float(s['gain']), int(s['it']), s['avg'], int(s['navg'])

    order = np.concatenate([np.arange(*E.where[k]) for k in keys])

    def numbers(x):
        """derivatives of log|psi| over the numbers, and the weight that undoes the guide. A walker where they overflow (a tight cluster, or right on a zero) counts nothing"""
        o = E.run(p, x, 2)
        O, w = o[3][:, order], 1 / (1 + guide * (o[2] ** 2).sum(1))
        off = ~(np.isfinite(O).all(1) & np.isfinite(w))  # an overflow (a tight cluster, or right on a zero) counts nothing
        if off.any():
            O[off], w[off] = 0, 0
        return O, w

    def move(n, guide):
        global x
        x, ac = E.sample(p, x, mc, n, cap2, rng.integers(2**62), guide)
        return ac

    def spin(x, w):
        """<S^2> for S_z = 0 with one random up electron per walker: N_down - N_up x sum over the down electrons of psi(swapped) / psi"""
        nd = c.n - c.nup
        y = np.repeat(x.reshape(N, 1, c.n, 2), nd, 1)
        i, j, k = rng.integers(c.nup, size=N)[:, None], np.arange(nd)[None], np.arange(N)[:, None]
        y[k, j, i] = x.reshape(N, c.n, 2)[k, c.nup + j]
        y[k, j, c.nup + j] = x.reshape(N, c.n, 2)[k, i]
        l0, s0 = E.run(p, x, 0)[:2]
        l, sg = E.run(p, y.reshape(-1, 2 * c.n), 0)[:2]
        return nd - c.nup * w @ (np.exp(l.reshape(N, nd) - l0[:, None]) * sg.reshape(N, nd) * s0[:, None]).sum(1) / w.sum()

    stuck = [np.zeros(N, bool)]  # walkers far off at their last use
    def tame(b):
        if not a.tame:
            return b
        r = np.sqrt((b**2 / ((b**2).mean(0) + 1e-30)).mean(1))
        return b * np.minimum(1, a.tame * np.median(r[r > 0]) / np.maximum(r, 1e-30))[:, None].astype(np.float32)

    def batch():
        """force, overlaps and curvatures from fresh samples; the walkers end one move further"""
        global x
        ac = move(a.nst, guide)
        e = np.nan_to_num(E.energy(p, x)[0], nan=1e9, posinf=1e9, neginf=1e9)
        O, w = numbers(x)
        med = np.median(e)
        ok, top = abs(e - med) < bad_(c), 5 * np.mean(np.clip(abs(e - med), 0, 0.3 * esc(c)))
        # A walker far off twice in a row sits in a spurious pocket and is pushed out of it, however low its energy. One that is far off only now is at a close pair or
        # near a zero, where the state is poor: its energy keeps its sign, or the force would point the wrong way (57 electrons carried from rs 20 to 10 got worse).
        ec = np.where(ok | ~stuck[0], np.clip(e, med - top, med + top), med + top)
        stuck[0] = ~ok
        if a.window:
            top = a.window * np.median(abs(e - med))
            ec = np.clip(e, med - top, med + top)
        x0, O0 = x, O
        O = O0 - (w @ O0 / w.sum()).astype(np.float32)
        Ow = tame(O * np.sqrt(w)[:, None].astype(np.float32))
        g = -(np.sqrt(w) * (ec - w @ ec / w.sum())).astype(np.float32) @ Ow / w.sum()
        for A in (S, D):
            A *= np.float32(a.memory)
        S[:] += (Ow.T @ Ow) * np.float32((1 - a.memory) / w.sum())
        for step, part in ((0.01, a.fast), (1.0, 1.0)):  # a short move for changes of high energy, which the long one cannot tell from 1 / t
            x, _ = E.sample(p, x0, step * mc, 1, cap2, rng.integers(2**62), guide)
            d = x - x0
            d -= box * np.round(d / box)
            Oz, v = numbers(x)
            v = np.sqrt(v * w)
            Oz = tame((Oz - O0) * np.sqrt(v)[:, None].astype(np.float32))
            D[:] += (Oz.T @ Oz) * np.float32((1 - a.memory) * part / (2 * v @ (d * d).mean(1)))
        W[0] = a.memory * W[0] + 1 - a.memory
        m = w * ok / (w * ok).sum()
        E0 = m @ e
        err = np.sqrt((m**2) @ (e - E0) ** 2)
        if a.window:  # the mean of all walkers, only cut at the window
            E0 = w @ ec / w.sum()
            err = np.sqrt((w**2) @ (ec - E0) ** 2) / w.sum()
        return ac, E0, np.sqrt(m @ (e - m @ e) ** 2), err, ok, g.astype(float), O, x0, w

    def save_(it):
        y, _ = E.sample(p, x, mc, 20, cap2, rng.integers(2**62))  # back to |psi|^2
        save(
            f,
            cfg=json.dumps(kw),
            x=y,
            it=it,
            key=np.asarray(jax.random.PRNGKey(it)),
            prev=np.zeros(P),
            mc=mc,
            avg=avg,
            keys=np.array(keys),
            F=F,
            gain=gain,
            navg=navg,
            **{'p_' + k: np.asarray(v) for k, v in p.items()},
        )

    move(a.burn, 0.0)
    guide = a.guide / np.median((E.run(p, x, 1)[2] ** 2).sum(1))
    move(a.burn, guide)
    Fw = 0
    for i in range(a.warm):
        Fw = Fw + batch()[5] / a.warm
    if not go_on:
        F = Fw
    print('%d numbers; first force and curvature from %d batches, t %.0f' % (P, a.warm, time.time() - T0), flush=True)
    tck = time.time()
    past = []  # the last states with a normal spread of the energy
    trail = []  # energy, its error, numbers and walkers of every step since the last return
    for it in range(it0, a.iters):
        t0 = time.time()
        ac, E0, sd, err, ok, g, O, x0, w = batch()
        if len(past) == 5 and (sd > 1.5 * np.median([q[2] for q in past]) or w @ ~ok > 0.003 * w.sum()):
            p, x, F = past[0][0], past[0][1], 0 * F
            a.clip, a.share, past = 0.7 * a.clip, 0.7 * a.share, []
            print(f'{it} back by 5 steps: spread {sd:.4f}, {(~ok).sum()} walkers far off; steps now at most {a.clip:.3f}', flush=True)
            for _ in range(5):  # fresh force
                F = F + batch()[5] / 5
            continue
        past = (past + [(p, x0, sd)])[-5:]
        # The weights of the small networks have flat directions. Noise can carry them so far that the linear model of a step fails, and the energy then climbs
        # slowly at a normal spread (seen at 57 electrons, rs 20, after 65 good steps). Then back to the mean of the best six steps.
        trail.append((E0, err, flat(p, keys), x0))
        if a.guard and len(trail) >= 12:
            means = np.convolve([q[0] for q in trail], np.ones(6) / 6, 'valid')
            j = int(np.argmin(means[:-6]))
            if means[-1] - means[j] > a.guard * np.sqrt(sum(q[1] ** 2 for q in trail[j : j + 6] + trail[-6:])) / 6 + 0.5e-6 * c.n:
                avg = np.mean([q[2] for q in trail[j : j + 6]], 0)
                p, x, F, navg = unflat(avg, p, keys), trail[j + 5][3], 0 * F, 6 if it >= a.iters // 2 else 0
                print(f'{it} energy climbs, {means[-1] / c.n * 1e6:.1f} after {means[j] / c.n * 1e6:.1f}: back to the mean of the best six steps', flush=True)
                a.clip, a.share, past, trail = 0.6 * a.clip, 0.6 * a.share, [], []
                for _ in range(5):  # fresh force
                    F = F + batch()[5] / 5
                continue
        mc *= np.exp(0.3 * (ac - 0.65))
        t1 = time.time()
        F = a.mu * F + (1 - a.mu) * g
        sc = np.sqrt(np.diag(S).astype(float) / W[0] + a.floor**2)
        M = (D + np.float32(a.soft * unit + max(gain, 0)) * S) / np.float32(W[0])
        M /= sc.astype(np.float32)[:, None]
        M /= sc.astype(np.float32)
        if P < 4000:
            M = M.astype(float)
        dg = np.diag(M).copy()
        for own in (1e-5, 1e-4, 1e-3, 1e-2):  # numbers that nearly do the same thing leave the matrix singular in single precision, more so at high density
            M[np.diag_indices(P)] = dg * M.dtype.type(1 + own) + M.dtype.type(a.damp * np.median(dg))
            try:
                q = sl.cho_solve(sl.cho_factor(M, lower=True, check_finite=False), (F / sc).astype(M.dtype)) / sc
                break
            except np.linalg.LinAlgError:
                print(f'{it} matrix singular with a damping of {own:g} of the diagonal', flush=True)
        else:
            raise SystemExit('the curvature matrix stays singular')
        gain = float(F @ q)
        size = np.sqrt(max(0, q @ (S @ q.astype(np.float32)) / W[0]))
        lr = min(a.share, a.clip / size)
        v, l0, u = flat(p, keys), E.value(p, x0), O @ q.astype(np.float32)
        for tr in range(8):  # a step must change log|psi| as the linear model says
            pn = unflat(v + lr * q, p, keys)
            l = E.value(pn, x0) - l0
            l = np.where(np.isfinite(l), l - np.median(l[np.isfinite(l)]), 0)
            pr, top = lr * np.sqrt(w @ u**2 / w.sum()), 8 * np.median(abs(l))
            act = np.sqrt(w @ np.clip(l, -top, top) ** 2 / w.sum())
            if act < 1.5 * pr and np.percentile(abs(l), 98) < 6 * pr:
                break
            lr *= 0.5
        if a.adapt:
            a.damp = min(0.1, 2 * a.damp) if tr else max(1e-3, a.damp * (1 - a.adapt))
        p = pn
        F = F - lr * (D @ q.astype(np.float32)) / W[0]
        v = flat(p, keys)
        if it >= a.iters // 2:
            navg += 1
            avg = avg + (v - avg) / navg
        else:
            avg = v
        print(
            f'{it} E {E0/c.n*1e6:.1f} +- {err/c.n*1e6:.1f} bad {(~ok).sum()} sd {sd:.4f} acc {ac:.2f} mc {mc:.3f} way {size:.2f} step {pr:.3f}/{act:.3f} still {gain/c.n*1e6:.2f}'
            + (f' damp {a.damp:.4f}' if a.adapt else '')
            + (f' S2 {spin(x0, w):.2f}' if c.nup * 2 == c.n and it % 5 == 4 else '')
            + f' t {time.time()-T0:.0f} ({t1-t0:.1f},{time.time()-t1:.1f})',
            flush=True,
        )
        if time.time() - tck > 120:
            save_(it + 1)
            tck = time.time()
    save_(a.iters)
