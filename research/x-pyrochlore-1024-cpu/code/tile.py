import numpy as np, itertools, pair, sys, time
from lat import pyro
def tile(f, small, big, nb):
    cs = list(itertools.product(*map(range, small))); cb = list(itertools.product(*map(range, big)))
    ix = {c: k for k, c in enumerate(cs)}
    F = np.zeros((len(cb)*nb,)*2)
    for a, ca in enumerate(cb):
        for b, c in enumerate(cb):
            d = tuple((c[k]-ca[k]) % small[k] for k in range(3))
            F[a*nb:(a+1)*nb, b*nb:(b+1)*nb] = f[0:nb, ix[d]*nb:(ix[d]+1)*nb]
    return (F+F.T)/2
if __name__ == '__main__':
    srcname, small, big, kind = sys.argv[1], tuple(map(int, sys.argv[2].split('x'))), tuple(map(int, sys.argv[3].split('x'))), sys.argv[4]
    nb = 16 if kind == 'pyrochlore-cubic' else 4
    src = np.load(srcname)['f'].astype(float)
    F = tile(src, small, big, nb)
    out = sys.argv[5]
    np.save(out, F)
    N, b, c = pyro(kind, big)
    cell = pair.Cell(N, b, 1., F)
    x = cell.start(16, 5)
    t=time.time()
    x, o, a, xs = cell.run(x, pair.HOST, 5, 60, 10, 2, 0, mode=0)
    print(out, 'host', pair.mean_se(o[...,0]/N), 'acc', a.mean(), 'asym', np.abs(F-F.T).max(), time.time()-t, flush=True)
