import sys, time, json, importlib.util, resource
import numpy as np
folder, inst_file, nconf = sys.argv[1], sys.argv[2], int(sys.argv[3])
sys.path.insert(0, folder)
spec = importlib.util.spec_from_file_location('hs', folder + '/host_state.py'); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
inst = json.load(open(inst_file)); L = inst['n_sites']; Nf = inst['params']['Nf']; U = inst['params']['U']
d = np.load(folder + '/state.npz'); nn = d['nn']
lp = m.build(folder + '/state.npz')
rng = np.random.default_rng(172)
def rand_cfg():
    x = np.zeros(2 * L, np.int8)
    for s in range(2):
        x[s * L + rng.choice(L, Nf, replace=False)] = 1
    return x
xs = np.array([rand_cfg() for _ in range(nconf)])
# warm compile
lp(xs[:4])
def eloc(xs):
    rows = []; index = []
    for i, x in enumerate(xs):
        start = len(rows); rows.append(x)
        for s in range(2):
            o = s * L
            for a in range(L):
                if x[o + a]:
                    for b in nn[a]:
                        b = int(b)
                        if b != a and not x[o + b]:
                            y = x.copy(); y[o + a] = 0; y[o + b] = 1; rows.append(y)
        index.append((start, len(rows)))
    R = np.array(rows)
    t = time.time(); out = lp(R); dt = time.time() - t
    E = []
    for i, (a, b) in enumerate(index):
        x = xs[i]
        e = U * np.sum(x[:L] * x[L:])
        # kinetic: sign omitted for timing only
        amp = np.exp(out[a + 1:b].real - out[a].real)
        e += -np.sum(amp)
        E.append(e)
    return dt, len(R), np.array(E)
t0 = time.time(); dt, nrows, E = eloc(xs); wall = time.time() - t0
print(json.dumps(dict(folder=folder, nconf=nconf, rows=nrows, rows_per_conf=nrows / nconf, logpsi_s=dt, rows_per_s=nrows / dt, conf_per_s=nconf / wall, wall_s=wall, finite=bool(np.isfinite(E).all()), rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)))
