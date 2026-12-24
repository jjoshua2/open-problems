"""several training files of one cell on shared samples:  python shared.py SAMPLES first.npz second.npz ...
the samples come from the first state; energies and differences to it with jackknife errors. NAME.npz@avg takes the averaged numbers.
Only for states close to each other: below about 0.5 in the last column the reweighted energies are off, use direct.py"""

from vmc import *


def load(f):
    f, _, avg = f.partition('@')
    s = dict(np.load(f, allow_pickle=True))
    p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
    return s, unflat(s['avg'], p, [str(k) for k in s['keys']]) if avg else p


if __name__ == '__main__':
    states = [load(f) for f in sys.argv[2:]]
    s, p0 = states[0]
    c = make_cfg(**json.loads(str(s['cfg'])))
    E = [Engine(c, p) for _, p in states]
    x, mc, cap2 = s['x'][:4096], float(s['mc']), 25 * (5 / c.rs) ** 1.55
    n = max(2, int(np.ceil(int(sys.argv[1]) / len(x))))
    e, l = [], []
    for i in range(n + 1):
        x, a = E[0].sample(p0, x, mc, 60 if i == 0 else 20, cap2, 1000 + i)
        if i == 0:
            continue
        r = [E[k].energy(states[k][1], x) for k in range(len(E))]
        e.append([q[0] / c.n * 1e6 for q in r])
        l.append([q[1] for q in r])
    e, l = np.array(e), np.array(l)  # [round][state][walker]
    med = np.median(e[:, 0])
    w5 = 12 * np.median(abs(e[:, 0] - med))
    e = np.clip(e, med - w5, med + w5)
    d = 2 * (l - l[:, :1])
    d -= np.median(d, axis=(0, 2), keepdims=True)
    w = np.exp(np.clip(d, -5, 5))
    blocks = [np.delete(np.arange(len(x)), slice(j * len(x) // 32, (j + 1) * len(x) // 32)) for j in range(32)]
    mean = lambda idx: (w[:, :, idx] * e[:, :, idx]).sum((0, 2)) / w[:, :, idx].sum((0, 2))
    m, j = mean(np.arange(len(x))), np.array([mean(b) for b in blocks])
    err = lambda v: np.sqrt(31 / 32 * ((v - v.mean(0)) ** 2).sum(0))
    for k, f in enumerate(sys.argv[2:]):
        share = w[:, k].sum() ** 2 / (w[:, k] ** 2).sum() / w[:, k].size
        print(
            '%-60s E %.2f +- %.2f   to the first %+.2f +- %.2f   spread %.1f  weights %.2f'
            % (f[-60:], m[k], err(j[:, k]), m[k] - m[0], err(j[:, k] - j[:, 0]), e[:, k].std(), share),
            flush=True,
        )
