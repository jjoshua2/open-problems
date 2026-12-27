"""U(1) Dirac mean field on the 576-site 2sqrt3 x 2sqrt3 torus: 0 flux per triangle, pi per hexagon."""
import numpy as np
from geom import *

def adjacency(N, B):
    adj = {i: [] for i in range(N)}
    for bi, (i, j, sh) in enumerate(B):
        adj[i].append((j, np.asarray(sh, float), bi))
        adj[j].append((i, -np.asarray(sh, float), bi))
    return adj

def cycles(adj, N, length):
    found = {}
    for s in range(N):
        stack = [(s, np.zeros(2), [s], [])]
        while stack:
            v, disp, path, bs = stack.pop()
            for w, sh, bi in adj[v]:
                nd = disp + sh
                if w == s and len(path) == length:
                    nodes = tuple(path)
                    rots = []
                    for p in (nodes, nodes[::-1]):
                        k = p.index(min(p)); rots.append(p[k:] + p[:k])
                    ck = min(rots)
                    found.setdefault(ck, (list(bs), nd.copy()))
                    continue
                if w in path or len(path) >= length:
                    continue
                stack.append((w, nd, path + [w], bs + [bi]))
    return found

def gf2_solve(A, b):
    A = A.copy() % 2; b = b.copy() % 2
    rows, cols = A.shape
    M = np.concatenate([A, b[:, None]], 1)
    piv_cols = []; r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c]:
                piv = i; break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        piv_cols.append(c); r += 1
    for i in range(r, rows):
        if M[i, -1]:
            return None
    x = np.zeros(cols, np.int8)
    for k, c in enumerate(piv_cols):
        x[c] = M[k, -1]
    return x

def winding_loops(adj, N):
    """Two non-contractible loops, along L1 and along L2, as bond lists with orientation."""
    loops = []
    for target in (L1, L2):
        # BFS in the covering: state (site, displacement)
        best = None
        for s in range(N):
            from collections import deque
            prev = {(s, (0.0, 0.0)): None}
            dq = deque([(s, np.zeros(2))])
            goal = None
            while dq:
                v, disp = dq.popleft()
                for w, sh, bi in adj[v]:
                    nd = disp + sh
                    k = (w, (round(nd[0], 6), round(nd[1], 6)))
                    if k in prev:
                        continue
                    prev[k] = ((v, (round(disp[0], 6), round(disp[1], 6))), bi)
                    if w == s and np.linalg.norm(nd - target) < 1e-6:
                        goal = k; break
                    if np.linalg.norm(nd) > np.linalg.norm(target) + 3:
                        continue
                    dq.append((w, nd))
                if goal:
                    break
            if goal:
                bs = []; k = goal
                while prev[k] is not None:
                    p, bi = prev[k]; bs.append(bi); k = p
                if best is None or len(bs) < len(best):
                    best = bs
                if best is not None and len(best) <= 8:
                    break
        loops.append(best)
    return loops

def mean_field(bc1, bc2):
    keys, idx, pos, sites = build()
    B = bonds(keys, idx, pos)
    N = len(pos)
    adj = adjacency(N, B)
    tri = cycles(adj, N, 3)
    hx = cycles(adj, N, 6)
    rows = []; rhs = []
    for ck, (bs, w) in tri.items():
        r = np.zeros(len(B), np.int8); 
        for b in bs: r[b] ^= 1
        rows.append(r); rhs.append(0)
    for ck, (bs, w) in hx.items():
        r = np.zeros(len(B), np.int8)
        for b in bs: r[b] ^= 1
        rows.append(r); rhs.append(1)
    loops = winding_loops(adj, N)
    for bs, want in zip(loops, (bc1, bc2)):
        r = np.zeros(len(B), np.int8)
        for b in bs: r[b] ^= 1
        rows.append(r); rhs.append(want)
    x = gf2_solve(np.array(rows), np.array(rhs, np.int8))
    if x is None:
        raise RuntimeError("inconsistent flux constraints")
    sign = np.where(x == 1, -1.0, 1.0)
    h = np.zeros((N, N))
    for bi, (i, j, sh) in enumerate(B):
        h[i, j] -= sign[bi]; h[j, i] -= sign[bi]
    return dict(N=N, bonds=[(i, j) for i, j, sh in B], h=h, sign=sign, loops=loops, ntri=len(tri), nhex=len(hx), pos=pos)

def spectrum(bc1, bc2):
    d = mean_field(bc1, bc2)
    e, v = np.linalg.eigh(d["h"])
    n = d["N"] // 2
    return d, e, v, e[n] - e[n - 1]

if __name__ == "__main__":
    for bc1 in (0, 1):
        for bc2 in (0, 1):
            d = mean_field(bc1, bc2)
            e = np.linalg.eigvalsh(d["h"])
            n = d["N"] // 2
            gap = e[n] - e[n - 1]
            print(f"bc {bc1}{bc2} loops {[len(l) for l in d['loops']]} tri {d['ntri']} hex {d['nhex']} gap {gap:.6f} E_fs/site {2*e[:n].sum()/d['N']/4:.6f} zero-modes {np.sum(np.abs(e) < 1e-8)}", flush=True)
