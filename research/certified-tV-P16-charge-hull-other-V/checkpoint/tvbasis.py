"""Signed translation blocks of periodic spinless fermions on Lx x Ly (exact Gaussian integers)."""
from math import comb

def sites(Lx, Ly):
    return [(x, y) for y in range(Ly) for x in range(Lx)]

def translate_perm(Lx, Ly, dx, dy):
    S = sites(Lx, Ly)
    idx = {p: i for i, p in enumerate(S)}
    return [idx[((x + dx) % Lx, (y + dy) % Ly)] for (x, y) in S]

def apply_perm(mask, perm):
    """Return (new mask, fermion sign) for moving each occupied site i -> perm[i], operators kept in site order."""
    occ = [i for i in range(len(perm)) if (mask >> i) & 1]
    img = [perm[i] for i in occ]
    # sign = parity of permutation sorting img
    inv = 0
    for a in range(len(img)):
        for b in range(a + 1, len(img)):
            if img[a] > img[b]:
                inv += 1
    nm = 0
    for j in img:
        nm |= 1 << j
    return nm, (-1) ** inv

def bonds(Lx, Ly):
    S = sites(Lx, Ly)
    idx = {p: i for i, p in enumerate(S)}
    B = []
    for (x, y) in S:
        if Lx > 2 or True:
            j = idx[((x + 1) % Lx, y)]
            if j != idx[(x, y)]:
                B.append((idx[(x, y)], j))
        j = idx[(x, (y + 1) % Ly)]
        if j != idx[(x, y)]:
            B.append((idx[(x, y)], j))
    return B

def hop_sign(mask, i, j):
    """c_i^dag c_j on mask with bit j set and bit i empty. Sign = (-1)^(occupied between)."""
    m = mask & ~(1 << j)
    lo, hi = min(i, j), max(i, j)
    between = bin(m & ((1 << hi) - 1) & ~((1 << (lo + 1)) - 1)).count('1')
    return (m | (1 << i)), (-1) ** between

# Gaussian integers as (re, im)
def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

def build_blocks(Lx, Ly, N):
    L = Lx * Ly
    perms = {(dx, dy): translate_perm(Lx, Ly, dx, dy) for dx in range(Lx) for dy in range(Ly)}
    masks = [m for m in range(1 << L) if bin(m).count('1') == N]
    seen = set()
    orbits = []
    for m in masks:
        if m in seen:
            continue
        orb = {}
        for g, p in perms.items():
            tm, s = apply_perm(m, p)
            orb.setdefault(tm, []).append((g, s))
        for tm in orb:
            seen.add(tm)
        orbits.append((m, orb))
    B = bonds(Lx, Ly)
    blocks = {}  # (kx,ky) -> list of basis vectors; each vector dict mask -> gaussian integer (unnormalized)
    dims = {}
    for kx in range(Lx):
        for ky in range(Ly):
            vecs = []
            for rep, orb in orbits:
                v = {}
                ok = True
                for tm, lst in orb.items():
                    acc = [0, 0]
                    for (dx, dy), s in lst:
                        # phase i^{-(kx dx + ky dy)}: i^{-1} = -i, i^{-2} = -1, i^{-3} = i
                        e = (-(kx * dx + ky * dy)) % 4
                        ph = [(1, 0), (0, 1), (-1, 0), (0, -1)][e]
                        acc[0] += s * ph[0]
                        acc[1] += s * ph[1]
                    v[tm] = tuple(acc)
                if all(c == (0, 0) for c in v.values()):
                    continue
                vecs.append(v)
            blocks[(kx, ky)] = vecs
    return blocks, B, len(masks)

def block_matrix(vecs, B, L, Vnum, Vden):
    """Scaled Hamiltonian Hden*H with Hden = Vden: entries Gaussian integers if Vnum,Vden integers."""
    index = []
    for a, v in enumerate(vecs):
        for m in v:
            index.append(m)
    # apply H to each mask
    n = len(vecs)
    # represent vectors by mask->coeff; compute <u|H|v> / <u|u> using a reference mask per u
    mats = [[(0, 0)] * n for _ in range(n)]
    # map mask -> list of (vec index)
    where = {}
    for a, v in enumerate(vecs):
        for m in v:
            where.setdefault(m, []).append(a)
    Hv = []
    for v in vecs:
        out = {}
        for m, c in v.items():
            W = 0
            for (i, j) in B:
                if (m >> i) & 1 and (m >> j) & 1:
                    W += 1
            d = Vnum * W
            out[m] = (out.get(m, (0, 0))[0] + d * c[0], out.get(m, (0, 0))[1] + d * c[1])
            for (i, j) in B:
                for (a, b) in ((i, j), (j, i)):
                    if (m >> b) & 1 and not (m >> a) & 1:
                        nm, s = hop_sign(m, a, b)
                        t = -Vden * s
                        o = out.get(nm, (0, 0))
                        out[nm] = (o[0] + t * c[0], o[1] + t * c[1])
        Hv.append(out)
    # norms
    norms = [sum(c[0] ** 2 + c[1] ** 2 for c in v.values()) for v in vecs]
    for b, hv in enumerate(Hv):
        for a, u in enumerate(vecs):
            # <u|Hv> = sum conj(u_m) hv_m ; divide by norm of u? Use <u|u> = norms[a]
            acc = (0, 0)
            for m, c in u.items():
                if m in hv:
                    h = hv[m]
                    acc = (acc[0] + c[0] * h[0] + c[1] * h[1], acc[1] + c[0] * h[1] - c[1] * h[0])
            # divide by norms[a]
            mats[a][b] = acc
    # Hermiticity
    for a in range(n):
        for b in range(n):
            x = mats[a][b]; y = mats[b][a]
            assert x[0] == y[0] and x[1] == -y[1], 'not Hermitian'
            if a == b:
                assert x[1] == 0
    return mats, norms
