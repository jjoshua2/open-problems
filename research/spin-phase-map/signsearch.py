"""Which signs should the weak amplitudes have?  Nearest-neighbour pair states that repeat every cubic cell (16 sites), strong bonds on the published hexagon pattern,
random signs on the others, short fits on the 128-site cube.   python3 signsearch.py first_seed last_seed steps samples out_prefix"""
import sys, time, numpy as np, wide, pair, opt
def cubic(B):
    """classes of pairs under cubic translations"""
    g = [tuple(range(B.N))]; seen = set(g)
    while g:
        a = np.array(g.pop())
        for v in np.eye(3):
            k = tuple(B.shift(v)[a])
            if k not in seen: seen.add(k); g.append(k)
    code = np.full((B.N, B.N), B.N**2)
    for a in seen: p = np.array(a); code = np.minimum(code, p[:, None] * B.N + p[None]); code = np.minimum(code, p[None] * B.N + p[:, None])
    return np.unique(code, return_inverse=True)[1].reshape(B.N, B.N).astype(np.int32)
if __name__ == "__main__":
    a, b, steps, S = map(int, sys.argv[1:5]); B = wide.Box("c2x2x2"); full = cubic(B); cls, K = wide.cut(B, full, .36); ch = B.pattern(); strong = {cls[q[i], q[j]] for t, q in enumerate(B.tet) for i, j in wide.PAIRS[ch[t]]}
    print(K - 1, "amplitudes,", len(strong), "strong;", full.max() + 1, "without the cutoff", flush=True)
    for s in range(a, b):
        r = np.random.default_rng(s); v = r.choice([-1, 1], K) * r.uniform(.1, .4, K); v[list(strong)] = 1.; v[-1] = 0; c = pair.Cell(B.N, B.b, 1., v[cls]); t0 = time.time(); x = np.empty((16, B.N), np.int32)
        for t, q in enumerate(B.tet):
            for i, j in wide.PAIRS[ch[t]]: u = r.choice([-1, 1], 16); x[:, q[i]] = u; x[:, q[j]] = -u     # one up, one down on each strong bond: never zero amplitude
        v, x, h = opt.optimise(c, cls, v, steps, S, rate=.1, seed=s, log=0, x=x, burn=40); e = np.array(h); print(s, "start %.4f" % e[0], "last quarter %.5f" % e[-steps // 4:].mean(), "previous %.5f" % e[-steps // 2:-steps // 4].mean(), f"{time.time() - t0:.0f} s", flush=True)
        np.savez(f"{sys.argv[5]}{s}.npz", f=v[cls].astype(np.float32), x=x, hist=h, box="c2x2x2")
