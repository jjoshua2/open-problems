"""energies of training files, each with its own samples:  python direct.py SAMPLES state.npz[@avg] ...   uHa per electron, errors from the walkers' means
with START=random the walkers start from uniform random positions instead of the training walkers: a check of the full runs with a separate sampler"""

from shared import *

if __name__ == '__main__':
    fresh = os.environ.get('START') == 'random'
    for f in sys.argv[2:]:
        s, p = load(f)
        c = make_cfg(**json.loads(str(s['cfg'])))
        E = Engine(c, p)
        x, mc, cap2 = s['x'][:4096], float(s['mc']), 25 * (5 / c.rs) ** 1.55
        if fresh:
            x = np.random.default_rng(12345).uniform(size=(4096, c.n, 2))
            x = spread(c, x).reshape(4096, -1)
            for t in (0.01, 0.03, 0.1, 0.3):
                x, a = E.sample(p, x, t * mc, 100, cap2, int(1e4 * t))
            x, a = E.sample(p, x, mc, 1500, cap2, 6)
        n = int(np.ceil(int(sys.argv[1]) / len(x)))
        x, a = E.sample(p, x, mc, 100, cap2, 7)
        e = []
        for i in range(n):
            x, a = E.sample(p, x, mc, 20, cap2, 1000 + i)
            e.append(E.energy(p, x)[0] / c.n * 1e6)
        e = np.array(e)
        med = np.median(e)
        w = 12 * np.median(abs(e - med))
        o = np.clip(e, med - w, med + w)
        m, r = o.mean(0), e.mean(0)
        print(
            '%-50s E %.2f +- %.2f   spread %.1f, outside %d of %d (without cutting them %.2f +- %.2f), acceptance %.2f%s'
            % (
                f[-50:],
                o.mean(),
                m.std() / np.sqrt(len(m)),
                o.std(),
                (abs(e - med) > w).sum(),
                e.size,
                r.mean(),
                r.std() / np.sqrt(len(r)),
                a,
                ', random starts' if fresh else '',
            ),
            flush=True,
        )
