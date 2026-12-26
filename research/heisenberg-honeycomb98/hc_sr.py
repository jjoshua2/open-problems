"""Translation-symmetric projected-pair SR on honeycomb 7x7. Zero columns (same-spin pairs) are frozen."""
import sys, os, time, numpy as np
sys.path.insert(0, 'repo/research/lattice-energy-factor')
import pair, opt

def setup():
    g = np.load('geom.npz'); nn = g['nn'].astype(np.int32); N = 98; L = 7
    cells = [(x, y) for x in range(L) for y in range(L)]
    cls = opt.classes(cells, (L, L), 2, (1, 1), symmetric=True)
    hop = np.zeros((N, N))
    for i, j in nn: hop[i, j] = hop[j, i] = -1.0
    e, v = np.linalg.eigh(hop)
    f0 = v[:, :N//2] @ v[:, :N//2].T
    K = int(cls.max()+1)
    v0 = np.array([f0.ravel()[cls.ravel()==k].mean() for k in range(K)])
    v0 = v0 / np.abs(v0).max()
    return nn, N, cls, v0

def run(seed, steps, S, rate, out, start=None, chains=32, log=10):
    nn, N, cls, v0 = setup()
    K = len(v0)
    v = v0.copy() if start is None else start.copy()
    c = pair.Cell(N, nn, 1.0, np.ascontiguousarray(v[cls]))
    x = c.start(chains, seed)
    sg = np.ones(N*N)
    hist=[]; t0=time.time(); T=max(1, S//chains); avg=[]
    active=None
    for it in range(steps):
        c.f = np.ascontiguousarray(v[cls])
        x, o, a, xs = c.run(x, pair.HOST, 1000*seed+it, 200 if it==0 else 3, T, 2, 0)
        e = o[..., 0].ravel(); X = xs.reshape(-1, N)
        O = np.empty((len(X), K))
        pair._l.derivs(N, c.f, K, np.ascontiguousarray(cls.ravel()), sg, len(X), np.ascontiguousarray(X), O)
        if active is None:
            active = np.where(O.std(0) > 1e-8)[0]
            print('active', len(active), 'of', K, flush=True)
        med = np.median(e)
        ok = np.abs(e-med) < 20*np.median(np.abs(e-med))+1e-9
        dv = np.zeros(K)
        dv[active] = opt.sr(O[ok][:, active], e[ok], rate, 1e-3)
        v = v + dv
        v = v / np.abs(v).max()
        hist.append(float(e.mean()/N))
        if it >= steps*0.75: avg.append(v.copy())
        if log and it % log == log-1:
            print(f'  step {it+1}: E/N {np.mean(hist[-log:]):.6f} var/N {e.var()/N:.4f} acc {a.mean():.3f} |dv| {np.abs(dv).max():.4f} {time.time()-t0:.0f}s', flush=True)
        np.savez(out, f=v[cls], x=x, hist=np.array(hist), v=v, cls=cls, kind='honeycomb', ext=np.array([7,7]))
    vf = np.mean(avg, 0) if avg else v
    np.savez(out, f=vf[cls], x=x, hist=np.array(hist), v=vf, cls=cls, kind='honeycomb', ext=np.array([7,7]))
    return vf, hist

if __name__ == '__main__':
    seed, steps, S, rate, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    start=None
    if len(sys.argv)>6:
        start=np.load(sys.argv[6])['v']
    vf, hist = run(seed, steps, S, rate, out, start=start)
    print('done', out, 'tail', hist[-5:], flush=True)
