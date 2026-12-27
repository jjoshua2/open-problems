import numpy as np, itertools
from geom import *
keys, idx, pos, sites = build()
B = bonds(keys, idx, pos)
N = len(pos)
# adjacency with displacement from i to image of j
adj = {i: [] for i in range(N)}
for bi, (i, j, sh) in enumerate(B):
    adj[i].append((j, sh, bi))
    adj[j].append((i, -sh, bi))

def cycles(length):
    found = {}
    for s in range(N):
        stack = [(s, np.zeros(2), [s], [])]
        while stack:
            v, disp, path, bs = stack.pop()
            for w, sh, bi in adj[v]:
                nd = disp + sh
                if w == s and len(path) == length:
                    # closed only if returns to same image? record winding
                    nodes = tuple(path)
                    # canonical: smallest rotation, both directions
                    rots = []
                    for p in (nodes, nodes[::-1]):
                        k = p.index(min(p))
                        rots.append(p[k:] + p[:k])
                    ck = min(rots)
                    if ck not in found:
                        found[ck] = (list(bs), nd.copy())
                    continue
                if w in path or len(path) >= length:
                    continue
                # avoid revisiting
                stack.append((w, nd, path + [w], bs + [bi]))
    return found

tri = cycles(3)
hexs = cycles(6)
print("3-cycles", len(tri), "6-cycles", len(hexs))
# hexagons: elementary ones are those whose bonds are not shared in a way... count bond usage
from collections import Counter
use = Counter()
for ck, (bs, w) in hexs.items():
    for b in bs: use[b] += 1
print("hex bond usage", Counter(use.values()))
# winding of cycles
wt = Counter(tuple(np.round(w, 6)) for _, (bs, w) in tri.items())
wh = Counter(tuple(np.round(w, 6)) for _, (bs, w) in hexs.items())
print("tri winding", wt)
print("hex winding", wh)
