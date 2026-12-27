import numpy as np, itertools, sys
sys.path.insert(0, 'src')
from ed import cluster

def disp(coords, Lx, Ly, bc, i, j):
    dx = coords[j][0] - coords[i][0]; dy = coords[j][1] - coords[i][1]
    if bc == 'O': return dx, dy, False, False
    best = None
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            ex, ey = dx + a * Lx, dy + b * Ly
            if (ex, ey) in [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]:
                return ex, ey, a != 0, b != 0
    raise RuntimeError((i, j, dx, dy))

def hopping(coords, bonds, Lx, Ly, bc, gauge='pi', ax=1, ay=1):
    N = len(coords)
    h = np.zeros((N, N), complex)
    for i, j in bonds:
        dx, dy, wx, wy = disp(coords, Lx, Ly, bc, i, j)
        if (dx, dy) in [(1, 0), (0, 1), (-1, 1)]:
            src, d = i, (dx, dy)
        else:
            src, d = j, (-dx, -dy)
        x, y = coords[src]
        if gauge == 'pi':
            g = 1.0 if d[1] == 0 else (-1.0) ** x
        elif gauge == '0':
            g = 1.0
        # boundary sign: did the bond wrap?
        if wx: g *= ax
        if wy: g *= ay
        h[i, j] -= g; h[j, i] -= g
    return h

def proj_f(h, nocc=None):
    e, v = np.linalg.eigh(h)
    N = len(e)
    if nocc is None: nocc = N // 2
    gap = e[nocc] - e[nocc - 1]
    U = v[:, :nocc]
    return U @ U.conj().T, gap, e

def configs(N):
    st = np.array([s for s in range(1 << N) if bin(s).count('1') == N // 2], dtype=np.int64)
    S = np.array([[1 if (s >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
    return st, S

def det_amp(f, S, marshall=True):
    N = S.shape[1]; n = N // 2
    out = np.zeros(len(S), complex)
    for k, s in enumerate(S):
        up = np.where(s > 0)[0]; dn = np.where(s < 0)[0]
        out[k] = np.linalg.det(f[np.ix_(up, dn)])
        if marshall and up.sum() % 2: out[k] = -out[k]
    return out

def energy_var(psi, st, bonds, N):
    pos = {int(s): k for k, s in enumerate(st)}
    num = 0j; 
    Hp = np.zeros(len(st), complex)
    for k, s in enumerate(st):
        s = int(s)
        for i, j in bonds:
            bi = (s >> i) & 1; bj = (s >> j) & 1
            if bi == bj: Hp[k] += 0.25 * psi[k]
            else:
                Hp[k] += -0.25 * psi[k] + 0.5 * psi[pos[s ^ (1 << i) ^ (1 << j)]]
    return (np.vdot(psi, Hp) / np.vdot(psi, psi)).real / N
