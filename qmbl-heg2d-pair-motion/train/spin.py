"""total spin of training files:  python spin.py WALKERS state.npz[@avg] ...   <S^2> = N_down (S_z = 0) minus the sum over pairs of psi(positions of up i and down j swapped) / psi"""

from shared import *

if __name__ == '__main__':
    for f in sys.argv[2:]:
        s, p = load(f)
        c = make_cfg(**json.loads(str(s['cfg'])))
        E = Engine(c, p)
        x, mc, cap2 = s['x'], float(s['mc']), 25 * (5 / c.rs) ** 1.55
        n = int(sys.argv[1])
        x = np.concatenate([x] * (n // len(x) + 1))[:n]
        x, _ = E.sample(p, x, mc, 100, cap2, 11)
        l0, sg = E.run(p, x, 0)[:2]
        tot = np.zeros(n)
        for i in range(c.nup):
            y = np.repeat(x.reshape(n, 1, c.n, 2), c.n - c.nup, 1)
            j = np.arange(c.nup, c.n)
            y[:, np.arange(len(j)), i] = x.reshape(n, c.n, 2)[:, j]
            y[:, np.arange(len(j)), j] = x.reshape(n, c.n, 2)[:, None, i]
            l, t = E.run(p, y.reshape(-1, 2 * c.n), 0)[:2]
            tot += (np.exp(l - np.repeat(l0, len(j))) * t * np.repeat(sg, len(j))).reshape(n, -1).sum(1)
        sz = (2 * c.nup - c.n) / 2
        v = sz * (sz + 1) + (c.n - c.nup) + 0 * tot
        # swapping the coordinates of an up and a down electron: psi keeps its sign convention, S^2 = Sz(Sz+1) + N_dn - sum over pairs
        q = v - tot
        m = np.array([b.mean() for b in np.array_split(q, 32)])
        print(
            '%-50s S^2 = %.2f +- %.2f   (median %.2f, trimmed mean %.2f)'
            % (f[-50:], q.mean(), m.std() / np.sqrt(31), np.median(q), np.clip(q, *np.percentile(q, [0.5, 99.5])).mean()),
            flush=True,
        )
