import numpy as np, jastrow

def logabs_det(conf, f):
    up = np.where(conf > 0)[0]; dn = np.where(conf < 0)[0]
    sign, ld = np.linalg.slogdet(f[np.ix_(up, dn)])
    return ld

def sample_host(f, V, v, chains=16, seed=1, burn=40, count=20, thin=2, start=None):
    N = len(f); rng = np.random.default_rng(seed)
    if start is None:
        X = np.array([rng.permutation(np.repeat([1, -1], N // 2)) for _ in range(chains)], np.int32)
    else:
        X = np.array(start, np.int32)
    samples = []
    acc = 0; prop = 0
    ld = np.array([logabs_det(x, f) for x in X])
    lj = np.array([jastrow.logj(x, V, v) for x in X])
    for sw in range(burn + count * thin):
        for c in range(chains):
            for k in range(N):
                i = int(rng.integers(N)); j = int(rng.integers(N))
                if X[c, i] == X[c, j]:
                    continue
                prop += 1
                y = X[c].copy(); y[i], y[j] = y[j], y[i]
                ld2 = logabs_det(y, f)
                lj2 = lj[c] + jastrow.delta_logj(X[c], i, j, V, v)
                if 2 * ((ld2 - ld[c]) + (lj2 - lj[c])) >= np.log(rng.random()):
                    X[c] = y; ld[c] = ld2; lj[c] = lj2; acc += 1
        if sw >= burn and (sw - burn) % thin == thin - 1:
            samples.append(X.copy())
    return X, np.array(samples), acc / max(prop, 1)
