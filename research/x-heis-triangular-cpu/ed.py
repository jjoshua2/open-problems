import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

def cluster(Lx, Ly, bc):
    coords = [(x, y) for x in range(Lx) for y in range(Ly)]
    idx = {c: i for i, c in enumerate(coords)}
    bonds = []
    for i, (x, y) in enumerate(coords):
        for dx, dy in [(1, 0), (0, 1), (-1, 1)]:
            xx, yy = x + dx, y + dy
            if bc == 'P':
                xx %= Lx; yy %= Ly
            j = idx.get((xx, yy))
            if j is None or j == i: continue
            bonds.append(tuple(sorted((i, j))))
    return coords, sorted(set(bonds))

def basis(N):
    st = np.array([s for s in range(1 << N) if bin(s).count('1') == N // 2], dtype=np.int64)
    return st

def hamiltonian(N, bonds):
    st = basis(N)
    D = len(st)
    order = np.argsort(st); sts = st[order]
    def lookup(t):
        k = np.searchsorted(sts, t)
        return order[k]
    rows = []; cols = []; vals = []
    diag = np.zeros(D)
    ar = np.arange(D)
    for i, j in bonds:
        bi = (st >> i) & 1; bj = (st >> j) & 1
        same = bi == bj
        diag += np.where(same, 0.25, -0.25)
        m = ~same
        t = st[m] ^ (1 << i) ^ (1 << j)
        rows.append(lookup(t)); cols.append(ar[m]); vals.append(np.full(m.sum(), 0.5))
    rows.append(ar); cols.append(ar); vals.append(diag)
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
    return st, H

if __name__ == '__main__':
    for Lx, Ly, bc in [(3, 4, 'O'), (3, 4, 'P'), (4, 4, 'O')]:
        co, b = cluster(Lx, Ly, bc)
        N = Lx * Ly
        st, H = hamiltonian(N, b)
        e, v = spla.eigsh(H, k=2, which='SA')
        o = np.argsort(e)
        print(Lx, Ly, bc, 'N', N, 'bonds', len(b), 'E0/site %.8f' % (e[o[0]] / N), 'E1/site %.6f' % (e[o[1]] / N), flush=True)
        np.savez(f'src/ed_{Lx}x{Ly}_{bc}.npz', st=st, psi=v[:, o[0]], e0=e[o[0]], bonds=np.array(b), coords=np.array(co))
