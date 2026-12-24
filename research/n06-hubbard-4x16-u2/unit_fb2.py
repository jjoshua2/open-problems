import numpy as np, engine as E, engine_prefix_backup as B
rng = np.random.default_rng(1)
n = 64; nf = 32
M = rng.normal(size=(n, nf))
stats = {'singular': 0, 'near': 0, 'bad_inv': 0, 'bad_ratio': 0, 'ok': 0}
for trial in range(400):
    M = rng.normal(size=(n, nf))
    occs = sorted(rng.permutation(n)[:nf]); m = sum(1 << int(s) for s in occs)
    i = int(rng.choice(occs)); unocc = [s for s in range(n) if s not in occs]; j = int(rng.choice(unocc))
    kind = trial % 3
    if kind == 0:
        k = int(rng.choice([s for s in occs if s != i])); M[j] = M[k]
    elif kind == 1:
        k = int(rng.choice([s for s in occs if s != i])); M[j] = M[k] + 1e-13 * rng.normal(size=nf)
    Ainv, occ, pos = E.sorted_inverse_G(M, np.uint64(m))
    p = pos[i]; r0 = M[j] @ Ainv[:, p]
    r, new, nocc, npos = E.hop_ratio_and_update(M, Ainv, occ, pos, np.uint64(m), i, j)
    m2 = m ^ (1 << i) ^ (1 << j)
    l0, s0 = E.logdet_sorted(M, np.array(occs)); o2s = sorted([s for s in occs if s != i] + [j]); l1, s1 = E.logdet_sorted(M, np.array(o2s))
    ref = 0.0 if l1 == -np.inf else s0 * s1 * np.exp(l1 - l0)
    if abs(r - ref) > 1e-8 * max(1, abs(ref)): stats['bad_ratio'] += 1
    if abs(r0) < 1e-12:
        stats['singular' if r0 == 0 else 'near'] += 1
        if ref != 0.0:
            A2, o2, p2 = E.sorted_inverse_G(M, np.uint64(m2))
            if np.abs(new - A2).max() > 1e-6 * max(1, np.abs(A2).max()) or not (nocc == o2).all() or not (npos == p2).all():
                stats['bad_inv'] += 1
                print('bad inv', r0, r, ref, np.abs(new - A2).max(), (nocc == o2).all(), (npos == p2).all())
        else:
            if r != 0.0: print('node ratio nonzero', r)
    else:
        stats['ok'] += 1
print(stats)
