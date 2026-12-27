import numpy as np
def mi(d, L):
    d = np.asarray(d) % L
    return np.where(d > L//2, d - L, d)
def sub_tables(f, L):
    N = L*L; I = np.arange(N); x, y = I//L, I % L
    tabs = {}
    for sx in range(2):
        for sy in range(2):
            rows = np.where((x % 2 == sx) & (y % 2 == sy))[0]
            dx = (x[None, :] - x[rows, None]) % L; dy = (y[None, :] - y[rows, None]) % L
            T = np.full((L, L), np.nan)
            for a in range(L):
                for b in range(L):
                    T[a, b] = f[rows][(dx == a) & (dy == b)].mean()
            tabs[(sx, sy)] = T
    return tabs
def lookup(T, Ls, dx, dy):
    # dx, dy signed minimum image on target; find source displacement with same signed value
    key = {}
    for a in range(Ls):
        for b in range(Ls):
            key[(int(mi(a, Ls)), int(mi(b, Ls)))] = T[a, b]
    out = np.full(dx.shape, np.nan)
    for idx in np.ndindex(dx.shape):
        k = (int(dx[idx]), int(dy[idx]))
        if k in key: out[idx] = key[k]
    return out
def transfer(fsrc, Ls, Lt, fallback):
    tabs = sub_tables(fsrc, Ls)
    N = Lt*Lt; I = np.arange(N); x, y = I//Lt, I % Lt
    f = fallback.copy()
    for i in range(N):
        sx, sy = int(x[i] % 2), int(y[i] % 2)
        dx = mi(x - x[i], Lt); dy = mi(y - y[i], Lt)
        vals = lookup(tabs[(sx, sy)], Ls, dx, dy)
        ok = np.isfinite(vals)
        f[i, ok] = vals[ok]
    return f
