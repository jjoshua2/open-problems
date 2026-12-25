"""Every sign choice of the 8 kinds of weak bond that respects the pattern's symmetry, short-range states, 128 sites.
python3 signs_all.py part parts amplitude out"""
import sys, itertools, json, numpy as np, wide, pair, pattern_symmetry as ps
def dimers(B, ch, C, r):
    x = np.empty((C, B.N), np.int32)
    for t, q in enumerate(B.tet):
        for i, j in wide.PAIRS[ch[t]]: u = r.choice([-1, 1], C); x[:, q[i]] = u; x[:, q[j]] = -u
    return x
def setup(box="c2x2x2"):
    B = wide.Box(box); ch = B.pattern(); S = ps.strong(B, ch); cls = ps.classes(B, ps.maps(B, S)); st = sorted({cls[tuple(s)] for s in S}); wk = sorted({cls[b] for b in map(tuple, B.b)} - set(st)); return B, ch, cls, st, wk
if __name__ == "__main__":
    k, n, amp = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); B, ch, cls, st, wk = setup(); r = np.random.default_rng(k); res = []
    for s in list(itertools.product((1, -1), repeat=len(wk)))[k::n]:
        v = np.zeros(cls.max() + 1); v[st] = 1; v[wk] = amp * np.array(s); c = pair.Cell(B.N, B.b, 1., v[cls]); x, o, a, _ = c.run(dimers(B, ch, 8, r), pair.HOST, k, 60, 60, 2, 0, mode=0); e, se = pair.mean_se(o[..., 0]); res.append((e / B.N, se / B.N, s))
    json.dump(res, open(sys.argv[4], "w"))
