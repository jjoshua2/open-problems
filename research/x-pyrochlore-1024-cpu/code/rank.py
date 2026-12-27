import numpy as np, time
t=time.time()
for fn in ('f1024_tile128.npy','f1024_tile432.npy','f1024_from432.npy'):
    F = np.load(fn)
    ev = np.linalg.eigvalsh(F)
    print(fn, 'eig min %.3g max %.3g' % (ev.min(), ev.max()), '|.|<1e-10:', int((np.abs(ev)<1e-10).sum()), '|.|<1e-6:', int((np.abs(ev)<1e-6).sum()), 'sym', np.abs(F-F.T).max(), flush=True)
    rng = np.random.default_rng(1)
    for k in range(3):
        p = rng.permutation(1024); up, dn = np.sort(p[:512]), np.sort(p[512:])
        s = np.linalg.svd(F[np.ix_(up, dn)], compute_uv=False)
        print('   D sv: min %.3g max %.3g, #<1e-10: %d' % (s.min(), s.max(), int((s<1e-10).sum())), flush=True)
print(time.time()-t)
