import numpy as np

def orbits(L, sym=True):
    N = L * L
    co = [(x, y) for x in range(L) for y in range(L)]
    idx = {c: i for i, c in enumerate(co)}
    def inv(i):
        x, y = co[i]
        return idx[(L - 1 - x, L - 1 - y)]
    def ref(i):
        x, y = co[i]
        return idx[(y, x)]
    lab = np.full((N, N), -1, np.int64)
    nxt = 0
    for i in range(N):
        for j in range(N):
            if i == j or lab[i, j] >= 0:
                continue
            orbit = [(i, j), (inv(i), inv(j))]
            if sym:
                orbit += [(ref(i), ref(j)), (ref(inv(i)), ref(inv(j)))]
                orbit += [(b, a) for a, b in list(orbit)]
            for a, b in orbit:
                lab[a, b] = nxt
            nxt += 1
    return lab.astype(np.int32), nxt

if __name__ == '__main__':
    for L in (4, 10, 14):
        lab, K = orbits(L)
        print(L, 'K', K)
