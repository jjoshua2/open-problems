"""Small pieces shared by the referee's programs: the Hamiltonian, commutators and the products X behind the stationarity rows.
A polynomial is a list of (number, [(x, y, spin, 1 for creation), ...]); spin 0 is up."""
UP, DN = 0, 1
POINT = ((1, 0, 0, 1), (-1, 0, 0, 1), (1, 0, 0, -1), (-1, 0, 0, -1), (0, 1, 1, 0), (0, -1, 1, 0), (0, 1, -1, 0), (0, -1, -1, 0))
NEAR, DIAG = ((1, 0), (-1, 0), (0, 1), (0, -1)), ((1, 1), (-1, 1), (1, -1), (-1, -1))

def cr(a, s): return (a[0], a[1], s, 1)
def an(a, s): return (a[0], a[1], s, 0)
def bond(a, b): return [(-1, [cr(p, s), an(q, s)]) for p, q in ((a, b), (b, a)) for s in (UP, DN)]
def dbl(a): return [(1, [cr(a, UP), an(a, UP), cr(a, DN), an(a, DN)])]
def image(p, g): return [(a, [(g[0] * x + g[1] * y, g[2] * x + g[3] * y, s, d) for x, y, s, d in u]) for a, u in p]
def ballots(n):
    """Patterns of n bits (bit j = position j, 1 = up) whose every beginning has at least as many ups as downs, in increasing order."""
    out = []
    for p in range(1 << n):
        l, ok = 0, True
        for j in range(n):
            l += 1 if p >> j & 1 else -1
            ok &= l >= 0
        if ok and l == 0: out.append(p)
    return out
def product(name):
    """The product of c' and c behind the name of a moment: 8 sites with numbers of creation and annihilation operators, and a ballot number.
    Creation: 1 = up. Annihilation: 1 = c_down, 0 = - c_up."""
    sites = [(int(name[4 * j]), int(name[4 * j + 1]), int(name[4 * j + 2]), int(name[4 * j + 3])) for j in range(8) if name[4 * j + 2] or name[4 * j + 3]]
    single = sum((c == 1) + (a == 1) for _, _, c, a in sites)
    p, at, sg, u = ballots(single)[int(name[32])] if single else 0, 0, 1, []
    for x, y, c, a in sites:
        if c == 1: u.append((x, y, DN if not p >> at & 1 else UP, 1)); at += 1
        if c == 2: u += [(x, y, UP, 1), (x, y, DN, 1)]
    for x, y, c, a in sites:
        if a == 1:
            down = p >> at & 1; at += 1
            u.append((x, y, DN if down else UP, 0)); sg = sg if down else -sg
        if a == 2: u += [(x, y, UP, 0), (x, y, DN, 0)]
    return [(sg, u)]
def commutator(h, X): return [(a * b, u + v) for a, u in h for b, v in X] + [(-a * b, v + u) for a, u in h for b, v in X]
def around(X, steps):
    """All bonds with these steps that touch a site of X, once each."""
    sites = {(q[0], q[1]) for _, u in X for q in u}
    return sorted({tuple(sorted((a, (a[0] + e[0], a[1] + e[1])))) for a in sites for e in steps})
def parts(X):
    """[H, X] for H = nearest hopping, diagonal hopping (both with amplitude -1) and the sum of n_up n_down, on the infinite lattice."""
    return (commutator([t for a, b in around(X, NEAR) for t in bond(a, b)], X), commutator([t for a, b in around(X, DIAG) for t in bond(a, b)], X),
            commutator([t for a in sorted({(q[0], q[1]) for _, u in X for q in u}) for t in dbl(a)], X))
def width(sites): return max(max(s[i] for s in sites) - min(s[i] for s in sites) for i in (0, 1)) + 1
def box(X, steps):
    """Largest side of the box of X and one of its bonds: [bond, X] needs a cell of at least this side."""
    sites = [(q[0], q[1]) for _, u in X for q in u]
    return max(width(sites + list(b)) for b in around(X, steps))
