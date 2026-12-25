"""Structure factors of the density and of the spin density:  python waves.py SAMPLES state.npz[@avg] ...
S(k) = <|sum_i exp(ikr_i)|^2> / N and the same with +1 for up and -1 for down electrons, by shells (k L / 2 pi)^2, next to the free electrons' values;
last line: Feynman's energy k^2 / S of a spin wave in units of the lowest kinetic energy of a wave"""

from shared import *

if __name__ == '__main__':
    for f in sys.argv[2:]:
        s, p = load(f)
        c = make_cfg(**json.loads(str(s['cfg'])))
        E, n = Engine(c, p), 4096
        x, mc, cap2 = s['x'][:n], float(s['mc']), 25 * (5 / c.rs) ** 1.55
        m = np.stack(np.meshgrid(range(-5, 6), range(-5, 6), indexing='ij'), -1).reshape(-1, 2)
        full = m
        m = m[(m[:, 0] > 0) | ((m[:, 0] == 0) & (m[:, 1] > 0))]
        m2 = (m**2).sum(1)
        shell = np.unique(m2)[:9]
        G, sp = 2 * np.pi / (c.L * c.rs) * m, np.where(np.arange(c.n) < c.nup, 1.0, -1.0)
        x, _ = E.sample(p, x, mc, 100, cap2, 3)
        C, Z = [], []
        for k in range(int(np.ceil(int(sys.argv[1]) / n))):
            x, _ = E.sample(p, x, mc, 20, cap2, 50 + k)
            ph = np.exp(1j * x.reshape(n, c.n, 2) @ G.T)
            rho, sig = ph.sum(1), (ph * sp[None, :, None]).sum(1)
            for A, r in ((C, rho), (Z, sig)):
                A.append(np.stack([(abs(r[:, m2 == v]) ** 2).mean(1) for v in shell], 1) / c.n)
        out = []
        for A in (C, Z):
            A = np.mean(A, 0)
            out.append((A.mean(0), A.std(0) / np.sqrt(n)))

        def free(nu):  # S(k) of nu free electrons of one spin, a closed shell
            occ = {tuple(v) for v in np.round(np.asarray(closed_shell(nu, 1.0)) / (2 * np.pi)).astype(int)}
            return np.array([1 - np.mean([sum((a[0] + q[0], a[1] + q[1]) in occ for a in occ) for q in m[m2 == v]]) / nu for v in shell])

        F = (c.nup * free(c.nup) + ((c.n - c.nup) * free(c.n - c.nup) if c.n > c.nup else 0)) / c.n
        row = lambda name, v, e=None: print(
            '  %-22s' % name + ' '.join('%6.3f' % a + ('(%2.0f)' % (1e3 * b) if e is not None else '    ') for a, b in zip(v, v if e is None else e))
        )
        print(f[-50:], '\n  %-22s' % 'shell' + ' '.join('%6d    ' % v for v in shell))
        row('density', *out[0])
        if c.n > c.nup:
            row('spin density', *out[1])
        row('free electrons', F)
        row('k^2 / S, ' + ('spin' if c.n > c.nup else 'density'), shell / out[1 if c.n > c.nup else 0][0])
        sys.stdout.flush()
