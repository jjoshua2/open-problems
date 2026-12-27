import numpy as np, sys, json
sys.path.insert(0, "/workspace/hubbard/research-index/verifier")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I

def load(name):
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/Heisenberg/{name}.json"))
    kind, size = I.triangular_dims(inst)
    cl = Hm.triangular_cluster(kind, size, inst["boundary"])
    return inst, kind, size, cl

def periods(kind, size):
    return ((size, 0), (0, size)) if kind == "LxL" else ((size, size), (-size, 2 * size))

def disp_from(cl, kind, size, i, j):
    """displacement (dx,dy) from i to j equal to one of TRI_NN or its negative, using periodic images"""
    co = cl["coords"]
    per = periods(kind, size)
    dx = co[j][0] - co[i][0]; dy = co[j][1] - co[i][1]
    D = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    if cl["boundary"] == "O":
        return (dx, dy)
    for a in range(-2, 3):
        for b in range(-2, 3):
            ex = dx + a * per[0][0] + b * per[1][0]
            ey = dy + a * per[0][1] + b * per[1][1]
            if (ex, ey) in D:
                return (ex, ey)
    raise RuntimeError("disp")

def dirac_hopping(cl, kind, size, ax=1, ay=-1):
    N = len(cl["coords"]); co = cl["coords"]
    h = np.zeros((N, N))
    L = size if kind == "LxL" else None
    for i, j, _ in cl["nn"]:
        d = disp_from(cl, kind, size, i, j)
        # orient so displacement is in TRI_NN = (1,0),(0,1),(-1,1)
        if d in [(1, 0), (0, 1), (-1, 1)]:
            src = i; dx, dy = d
        else:
            src = j; dx, dy = -d[0], -d[1]
        x, y = co[src]
        g = 1.0 if dy == 0 else (-1.0) ** x
        if kind == "LxL" and cl["boundary"] == "P":
            if not 0 <= x + dx < size: g *= ax
            if y + dy >= size: g *= ay
        h[i, j] -= g; h[j, i] -= g
    return h

def projector_f(h):
    e, v = np.linalg.eigh(h)
    N = len(e)
    gap = e[N // 2] - e[N // 2 - 1]
    n = (np.arange(N) < N // 2).astype(float)
    return (v * n) @ v.T * N / 2, gap, e
