"""What would a purer total spin gain?  python project.py SAMPLES state.npz[@avg] ...
Linear response to psi' = (1 - a (S^2 - <S^2>)) psi, exact for the state: q = S^2 psi / psi from all swaps of an up and a down electron,
force F = cov(q, E_L), curvature D = <dq^2> / (2 t) over one move, overlap S = var q.  Sampled with more weight near the zeros and weighted back."""

from shared import *

if __name__ == '__main__':
    for f in sys.argv[2:]:
        s, p = load(f)
        c = make_cfg(**json.loads(str(s['cfg'])))
        E, nd, n = Engine(c, p), c.n - c.nup, 4096
        x, mc, cap2 = s['x'][:n], float(s['mc']), 25 * (5 / c.rs) ** 1.55
        box = c.L * c.rs

        def spin(x):
            l0, s0 = E.run(p, x, 0)[:2]
            q = np.full(n, float(nd))
            j = np.arange(nd)
            for i in range(c.nup):
                y = np.repeat(x.reshape(n, 1, c.n, 2), nd, 1)
                y[:, j, i] = x.reshape(n, c.n, 2)[:, c.nup :]
                y[:, j, c.nup + j] = x.reshape(n, c.n, 2)[:, None, i]
                l, t = E.run(p, y.reshape(-1, 2 * c.n), 0)[:2]
                q -= (np.exp(l - np.repeat(l0, nd)) * t * np.repeat(s0, nd)).reshape(n, nd).sum(1)
            return q

        x, _ = E.sample(p, x, mc, 60, cap2, 1)
        guide = 1 / np.median((E.run(p, x, 1)[2] ** 2).sum(1))
        weight = lambda x: 1 / (1 + guide * (E.run(p, x, 1)[2] ** 2).sum(1))
        x, _ = E.sample(p, x, mc, 60, cap2, 2, guide)
        rows = []
        for k in range(int(np.ceil(int(sys.argv[1]) / n))):
            x, _ = E.sample(p, x, mc, 15, cap2, 100 + 2 * k, guide)
            e, w, q = E.energy(p, x)[0], weight(x), spin(x)
            z, _ = E.sample(p, x, mc, 1, cap2, 101 + 2 * k, guide)
            d = z - x
            d -= box * np.round(d / box)
            rows.append(np.stack([w, e, q, np.sqrt(w * weight(z)), spin(z) - q, (d * d).mean(1)], 1))
            x = z
        r = np.concatenate(rows)
        med = np.median(r[:, 1])
        top = 12 * np.median(abs(r[:, 1] - med))
        r[:, 1] = np.clip(r[:, 1], med - top, med + top) - med
        U = 1e6 / c.n
        gap = (2 * np.pi / c.L) ** 2 / (2 * c.rs**2)

        def out(r):
            w, e, q, v, dq, d2 = r.T
            m = lambda a: w @ a / w.sum()
            S, F, D = m(q * q) - m(q) ** 2, m(q * e) - m(q) * m(e), (v @ dq**2) / (2 * v @ d2)
            # lowest state of the space (psi, q psi): energies (0, F; F, D) with overlaps (1, S)
            h, o = D / S, F / np.sqrt(S)
            return np.array([m(q), S, h / gap, F / S * U, h * U, (h / 2 - np.sqrt(h * h / 4 + o * o)) * U])

        full = out(r)
        J = np.array([out(np.delete(r, np.arange(k, len(r), 32), 0)) for k in range(32)])
        err = np.sqrt(31 / 32 * ((J - J.mean(0)) ** 2).sum(0))
        names = '<S^2>|var S^2|energy of the change, lowest waves|slope dE/d<S^2>, uHa/e|energy of the change, uHa/e|gain of a purer spin, uHa/e'.split('|')
        print(f[-50:], len(r), 'samples;', '; '.join('%s %.2f +- %.2f' % t for t in zip(names, full, err)), flush=True)
