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
    ap.add_argument('--damp', type=float, default=1e-3)
    ap.add_argument('--floor', type=float, default=0.2, help='numbers whose derivative varies less than this move less')
    ap.add_argument('--fromavg', type=int, default=1)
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

    def move(n):
        global x
        x, ac = E.sample(p, x, mc, n, cap2, rng.integers(2**62))
        return ac

    def spin():
        """<S^2> for S_z = 0 with one random up electron per walker: N_down - N_up x sum over the down electrons of psi(swapped) / psi"""
        nd = c.n - c.nup
        y = np.repeat(x.reshape(N, 1, c.n, 2), nd, 1)
        i, j = rng.integers(c.nup, size=N)[:, None], np.arange(nd)[None]
        w = np.arange(N)[:, None]
        y[w, j, i] = x.reshape(N, c.n, 2)[w, c.nup + j]
        y[w, j, c.nup + j] = x.reshape(N, c.n, 2)[w, i]
        l0, s0 = E.run(p, x, 0)[:2]
        l, sg = E.run(p, y.reshape(-1, 2 * c.n), 0)[:2]
        q = nd - c.nup * (np.exp(l.reshape(N, nd) - l0[:, None]) * sg.reshape(N, nd) * s0[:, None]).sum(1)
        return np.clip(q, *np.percentile(q, [0.2, 99.8])).mean()

    def batch():
        """force, overlaps and curvatures from fresh samples; the walkers end one move further"""
        global x
        ac = move(a.nst)
        e, O = E.energy(p, x)[0], E.numbers(p, x, keys)
        med = np.median(e)
        ok = abs(e - med) < bad_(c)
        w = 5 * np.mean(np.clip(abs(e - med), 0, 0.3 * esc(c)))
        ec = np.clip(e, med - w, med + w)
        z, _ = E.sample(p, x, mc, 1, cap2, rng.integers(2**62))
        d = z - x
        d -= box * np.round(d / box)
        dO = E.numbers(p, z, keys) - O
        O -= O.mean(0)
        g = -(ec - ec.mean()).astype(np.float32) @ O / N
        for A, B, t in ((S, O, 1.0), (D, dO, 2 * np.mean(d * d))):
            A *= np.float32(a.memory)
            A += (B.T @ B) * np.float32((1 - a.memory) / (t * N))
        W[0] = a.memory * W[0] + 1 - a.memory
        x0, x = x, z
        return ac, e, ok, g.astype(float), O, x0

    def save_(it):
        save(
            f,
            cfg=json.dumps(kw),
            x=x,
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

    move(a.burn)
    Fw = 0
    for i in range(a.warm):
        ac, e, ok, g, O, x0 = batch()
        Fw = Fw + g / a.warm
    if not go_on:
        F = Fw
    print('%d numbers; first force and curvature from %d batches, t %.0f' % (P, a.warm, time.time() - T0), flush=True)
    c_ = np.zeros(P)
    tck = time.time()
    for it in range(it0, a.iters):
        t0 = time.time()
        ac, e, ok, g, O, x0 = batch()
        mc *= np.exp(0.3 * (ac - 0.65))
        t1 = time.time()
        F = a.mu * F + (1 - a.mu) * g
        sc = np.sqrt(np.diag(S).astype(float) / W[0] + a.floor**2)
        M = (D + np.float32(a.soft * unit + max(gain, 0)) * S) / np.float32(W[0])
        M /= sc.astype(np.float32)[:, None]
        M /= sc.astype(np.float32)
        M[np.diag_indices(P)] += np.float32(a.damp * np.median(np.diag(M)))
        q = sl.cho_solve(sl.cho_factor(M, lower=True, overwrite_a=True, check_finite=False), (F / sc).astype(np.float32)) / sc
        gain = float(F @ q)
        size = np.sqrt(max(0, q @ (S @ q.astype(np.float32)) / W[0]))
        lr = min(a.share, a.clip / size)
        v, l0, u = flat(p, keys), E.value(p, x0), O @ q.astype(np.float32)
        for tr in range(8):  # a step must change log|psi| as the linear model says
            pn = unflat(v + lr * q, p, keys)
            l = (E.value(pn, x0) - l0)[ok]
            l -= np.median(l)
            pr, act = lr * float(u[ok].std()), float(np.sqrt(np.mean(np.clip(l, -8 * np.median(abs(l)), 8 * np.median(abs(l))) ** 2)))
            if act < 1.5 * pr and np.percentile(abs(l), 99) < 6 * pr:
                break
            lr *= 0.5
        p = pn
        F = F - lr * (D @ q.astype(np.float32)) / W[0]
        v = flat(p, keys)
        if it >= a.iters // 2:
            navg += 1
            avg = avg + (v - avg) / navg
        else:
            avg = v
        eo = e[ok]
        print(
            f'{it} E {eo.mean()/c.n*1e6:.1f} +- {eo.std()/np.sqrt(N)/c.n*1e6:.1f} bad {(~ok).sum()} sd {eo.std():.4f} acc {ac:.2f} mc {mc:.3f} way {size:.2f} step {pr:.3f}/{act:.3f} still {gain/c.n*1e6:.2f}'
            + (f' S2 {spin():.2f}' if c.nup * 2 == c.n and it % 5 == 4 else '')
            + f' t {time.time()-T0:.0f} ({t1-t0:.1f},{time.time()-t1:.1f})',
            flush=True,
        )
        if time.time() - tck > 120:
            save_(it + 1)
            tck = time.time()
    save_(a.iters)
