
"""Group the determinants of an expanded CI state into exact cubic-symmetry orbits (shells).
python shells.py rs Kmax out.npz   -> D (K,7), c (K,), shell (K,), nsh"""
import os, sys, itertools, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d")
from read_dump import read
from expand import expand

def shells_of(K, D):
    idx = {tuple(k): i for i, k in enumerate(K.tolist())}
    G = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]
    img = {}
    for p, s in G:
        img[(p, s)] = np.array([idx[tuple(int(K[a][p[d]] * s[d]) for d in range(3))] for a in range(len(K))])
    key_of = {}
    for i, row in enumerate(D):
        best = None
        for g in G:
            t = tuple(sorted(img[g][row].tolist()))
            if best is None or t < best: best = t
        key_of[i] = best
    keys = sorted(set(key_of.values())); kid = {k: j for j, k in enumerate(keys)}
    return np.array([kid[key_of[i]] for i in range(len(D))])

if __name__ == "__main__":
    rs = float(sys.argv[1]); Kmax = int(sys.argv[2]); out = sys.argv[3]
    K, occ, V = read(os.environ.get("DUMP", "/workspace/x_sc7_3d/d6.bin"))
    key = min(V, key=lambda r: abs(r - rs))
    Dd, cc = expand(K, occ, V[key], thr=1e-4)
    o = np.argsort(-np.abs(cc), kind="stable")
    # extend to a shell boundary
    a = np.abs(cc[o])
    n = Kmax
    while n < len(a) and abs(a[n] - a[n - 1]) < 1e-12 * max(1, a[n - 1]): n += 1
    D, c = Dd[o[:n]], cc[o[:n]]
    sh = shells_of(K, D)
    # renumber shells by first appearance
    order = {}; sh2 = []
    for v in sh:
        if v not in order: order[v] = len(order)
        sh2.append(order[v])
    sh = np.array(sh2)
    c = c / np.linalg.norm(c)
    np.savez(out, K=K, D=D, c=c, shell=sh, nsh=len(order), rs=rs)
    print("rs", rs, "ndet", n, "shells", len(order), "sizes", np.bincount(sh).tolist())
    for j in range(len(order)):
        v = c[sh == j]; print("  shell", j, "size", len(v), "c range", v.min(), v.max(), "|c| distinct", len(np.unique(np.round(np.abs(v), 12))))
