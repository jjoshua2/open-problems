import sys, time; from model import *
name, N, ir = sys.argv[1], int(sys.argv[2]), sys.argv[3]; c = Cell(name, N, 8, ir); m = Model(c, [pair(c)]); mul = c.mul; big = float(sys.argv[4]); t = time.time(); print(c.E0)
i = m.names.index
for s in map(int, sys.argv[5:]):
    rng = np.random.default_rng(s); best = (9, None)
    for _ in range(40):
        th = m.start(int(rng.integers(1 << 30)), 1) if rng.random() < .5 else np.concatenate([rng.normal(size=m.nf), np.zeros(m.n - m.nf)]); th[i("g")] = rng.uniform(-2.5, -.5); th[i("Jss1")] = rng.uniform(-.8, .1); th[i("Jpp1")] = rng.uniform(-.5, .5); v = m.wf(th); o = -(v @ c.v0) ** 2
        if o < best[0]: best = (o, th)
    th = best[1]; c.mul = lambda X: mul(X) - big * np.multiply.outer(c.v0, c.v0 @ X); m.shifts = (1e-2, .3, 5.)
    for it in range(12): th, E = m.step(th)
    v = m.wf(th); o1 = (v @ c.v0) ** 2; c.mul = mul; e1 = m.energy(th); m.shifts = (1e-3, .1, 3.)
    for it in range(12): th, E = m.step(th)
    np.save(f"guide_{name}_{N}_{ir}_{s}.npy", th); v = m.wf(th); print(s, "start ov %.4f guided ov %.4f E %.5f -> E %.6f ov %.4f |g| %.1e" % (-best[0], o1, e1, E, (v @ c.v0) ** 2, m.gn), np.round(th[:m.nf] / np.linalg.norm(th[:m.nf]), 2), "%.0fs" % (time.time() - t), flush=True)
