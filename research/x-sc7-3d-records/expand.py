import numpy as np, itertools
from read_dump import read

def group():
    G = []
    for p in itertools.permutations(range(3)):
        for s in itertools.product((1,-1), repeat=3):
            G.append((p, s))
    return G

def expand(K, occ, c, thr=0.0):
    """symmetry-adapted orbit coefficients -> coefficients of individual determinants (tuples of orbital indices, ascending)"""
    M = len(K); G = group(); idx0 = {tuple(k): i for i, k in enumerate(K.tolist())}
    hf = [tuple(v) for v in [(0,0,0),(-1,0,0),(0,-1,0),(0,0,-1),(0,0,1),(0,1,0),(1,0,0)]]
    CHI = []
    for p, s in G:
        img = [idx0[tuple(int(np.array(v)[list(p)][d] * s[d]) for d in range(3))] for v in hf]
        CHI.append((-1)**sum(img[i] > img[j] for i in range(7) for j in range(i+1, 7)))
    idx = {tuple(k): i for i, k in enumerate(K.tolist())}
    keep = np.where(np.abs(c) > thr)[0]
    out = {}
    for I in keep:
        o = occ[I]
        seen = {}
        for (p, s), chi in zip(G, CHI):
            img = []; sg = chi
            for a in o:
                v = tuple(int(K[a][p[d]] * s[d]) for d in range(3)); img.append(idx[v])
            # sign of sorting
            perm = list(img)
            for i in range(7):
                for j in range(i+1, 7):
                    if perm[i] > perm[j]: sg = -sg
            key = tuple(sorted(img))
            if key in seen:
                if seen[key] != sg: seen[key] = 0
            else: seen[key] = sg
        img_list = [(k, s) for k, s in seen.items() if s != 0]
        cnt = len(img_list)
        for k, s in img_list:
            out[k] = out.get(k, 0.0) + c[I] * s / np.sqrt(cnt)
    keys = list(out.keys()); vals = np.array([out[k] for k in keys])
    return np.array(keys, dtype=np.int16), vals
