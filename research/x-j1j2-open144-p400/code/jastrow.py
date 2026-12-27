"""Spin Jastrow on the open square, classes by distance shell and by edge/bulk of the pair."""
import numpy as np

def pair_classes(L, kind="nn_nnn_edge"):
    N = L * L
    I = np.arange(N); x, y = I // L, I % L
    def edge(i):
        return x[i] in (0, L - 1) or y[i] in (0, L - 1)
    V = np.zeros((N, N))
    labels = {}
    nxt = 0
    for i in range(N):
        for j in range(i + 1, N):
            dx, dy = abs(int(x[i] - x[j])), abs(int(y[i] - y[j]))
            d2 = dx * dx + dy * dy
            if kind == "nn_nnn_edge":
                if d2 == 1: shell = 0
                elif d2 == 2: shell = 1
                else: continue
                eb = int(edge(i) or edge(j))
                key = (shell, eb)
            elif kind == "dist":
                if d2 > 8: continue
                key = (d2,)
            else:
                raise ValueError(kind)
            if key not in labels:
                labels[key] = nxt; nxt += 1
            V[i, j] = V[j, i] = labels[key] + 1  # store class+1, 0 = none
    return V, labels

def logj(conf, V, v):
    # sum_{i<j} v_class s_i s_j
    s = conf.astype(float)
    M = np.where(V > 0, v[(V - 1).astype(int)], 0.0)
    return 0.5 * s @ M @ s

def delta_logj(conf, a, b, V, v):
    """change when opposite spins at a and b are exchanged."""
    # after swap, s_a and s_b swap, and since they differ, s_a -> -s_a, s_b -> -s_b
    s = conf.astype(float)
    Mrow = lambda i: np.where(V[i] > 0, v[(V[i] - 1).astype(int)], 0.0)
    # delta = -2 s_a * sum_{k != a,b} v_ak s_k - 2 s_b * sum_{k != a,b} v_bk s_k
    # because each endpoint flips
    va, vb = Mrow(a), Mrow(b)
    mask = np.ones(len(s), bool); mask[a] = False; mask[b] = False
    return -2 * s[a] * np.dot(va[mask], s[mask]) - 2 * s[b] * np.dot(vb[mask], s[mask])
