"""Referee's own expansion in SPIN orbitals (no spin reduction, no table of the author).

Modes i = p + r*s (s = 0 up, 1 down). An operator is  C + sum g[i,j] c+_i c_j + sum_{a,b} K[a,b] P+_a P_b  with P_a = c_j c_i for the pair a = (i < j).
Own normal ordering (derived by hand, valid for any coinciding indices because only {c_i, c+_j} = d_ij, {c,c} = 0 are used):

  c_e c_f c+_c c+_b = d_fc d_eb - d_fb d_ec - d_fc c+_b c_e + d_fb c+_c c_e + d_ec c+_b c_f - d_eb c+_c c_f + c+_c c+_b c_e c_f        (holes)
  (c+_a c_b)+ (c+_d c_e) = d_ad c+_b c_e + c+_b c+_d c_e c_a                                                                        (moved)
  {(c+_a c_b c_c)+, c+_d c_e c_f} = d_ad c+_c c+_b c_e c_f + (d_fc d_eb - d_fb d_ec) c+_d c_a - d_fc c+_d c+_b c_e c_a + d_fb c+_d c+_c c_e c_a
                                    + d_ec c+_d c+_b c_f c_a - d_eb c+_d c+_c c_f c_a          (the six-operator products are c+_d c+_c c+_b c_e c_f c_a, once - and once +)
  {c+_x, c+_a c_b c_c} = d_cx c+_a c_b - d_bx c+_a c_c,     {c+_x, c_y} = d_xy

All spin components are summed explicitly: S (1), T (3), E (1), V (3), A (2, mean), B (4, mean).
Floor for N electrons: c+_i c_j = sum_k c+_i c+_k c_k c_j / (N-1); the matrix <P+_a P_b> is positive with trace N(N-1)/2, so
E >= C + N(N-1)/2 * least eigenvalue of the full spin-orbital pair matrix."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

class Op:
    def __init__(s, r):
        s.r, s.m = r, 2 * r
        m = s.m
        i, j = np.triu_indices(m, 1)
        s.I, s.J, s.n = i, j, len(i)
        s.pid = np.zeros((m, m), int); s.pid[i, j] = np.arange(s.n); s.pid[j, i] = np.arange(s.n)
        s.sg = np.zeros((m, m)); s.sg[i, j] = 1; s.sg[j, i] = -1
        s.C = 0.0; s.g = np.zeros((m, m)); s.K = np.zeros((s.n, s.n))
        s.aC = 0.0; s.ag = np.zeros((m, m)); s.aK = np.zeros((s.n, s.n)); s.cnt = 0          # sums of the sizes, number of calls x repeated places
    def c0(s, v): s.C += float(np.sum(v)); s.aC += float(np.sum(np.abs(v))); s.cnt += np.size(v)
    def c1(s, i, j, v):                        # v c+_i c_j
        k = i * s.m + j
        s.g += np.bincount(k, v, s.m**2).reshape(s.m, s.m); s.ag += np.bincount(k, np.abs(v), s.m**2).reshape(s.m, s.m)
        if len(k): s.cnt += int(np.bincount(k).max())
    def c2(s, i, j, k, l, v):                  # v c+_i c+_j c_k c_l
        w = v * s.sg[i, j] * -s.sg[k, l]       # c+_i c+_j = + P+ for i < j; c_k c_l = + P for k > l
        on = w != 0
        q = (s.pid[i, j] * s.n + s.pid[k, l])[on]; w = w[on]
        s.K += np.bincount(q, w, s.n**2).reshape(s.n, s.n); s.aK += np.bincount(q, np.abs(w), s.n**2).reshape(s.n, s.n)
        if len(q): s.cnt += int(np.bincount(q).max())

def holes(O, v, X, Y):
    """v (c_e c_f) (c_b c_c)+ , X = (e, f), Y = (b, c): (c_b c_c)+ = c+_c c+_b"""
    e, f = X; b, c = Y
    for on, fn in (((f == c) & (e == b), lambda o: O.c0(v[o])), ((f == b) & (e == c), lambda o: O.c0(-v[o])),
                   (f == c, lambda o: O.c1(b[o], e[o], -v[o])), (f == b, lambda o: O.c1(c[o], e[o], v[o])),
                   (e == c, lambda o: O.c1(b[o], f[o], v[o])), (e == b, lambda o: O.c1(c[o], f[o], -v[o]))):
        fn(on)
    O.c2(c, b, e, f, v)

def moved(O, v, X, Y):
    a, b = X; d, e = Y
    on = a == d
    O.c1(b[on], e[on], v[on]); O.c2(b, d, e, a, v)

def triple(O, v, X, Y):
    a, b, c = X; d, e, f = Y
    o = a == d; O.c2(c[o], b[o], e[o], f[o], v[o])
    o = (f == c) & (e == b); O.c1(d[o], a[o], v[o])
    o = (f == b) & (e == c); O.c1(d[o], a[o], -v[o])
    o = f == c; O.c2(d[o], b[o], e[o], a[o], -v[o])
    o = f == b; O.c2(d[o], c[o], e[o], a[o], v[o])
    o = e == c; O.c2(d[o], b[o], f[o], a[o], v[o])
    o = e == b; O.c2(d[o], c[o], f[o], a[o], -v[o])

def single_triple(O, v, x, Y):
    a, b, c = Y
    o = c == x; O.c1(a[o], b[o], v[o])
    o = b == x; O.c1(a[o], c[o], -v[o])

h2, t3 = .5**.5, 3**-.5
def comps(r, kind, ops):
    """List over spin components of lists of (factor array, modes...) strings."""
    x = [ops[:, i] for i in range(ops.shape[1])]
    u, d = 0, r
    if kind == "S":
        p, q = x; n = np.where(p == q, h2, 1.) * h2
        return [[(n, (p + u, q + d)), (-n, (p + d, q + u))]]
    if kind == "T":
        p, q = x; o = np.ones(len(p))
        return [[(o, (p, q))], [(o, (p + r, q + r))], [(h2 * o, (p, q + r)), (h2 * o, (p + r, q))]]
    if kind == "E":
        p, q = x; o = np.ones(len(p)); return [[(o, (p, q)), (o, (p + r, q + r))]]
    if kind == "V":                                    # sigma_x, sigma_y -> sqrt2 sigma_+, sqrt2 sigma_-
        p, q = x; o = np.ones(len(p)); return [[(o, (p, q)), (-o, (p + r, q + r))], [(2**.5 * o, (p, q + r))], [(2**.5 * o, (p + r, q))]]
    a, b, c = x; o = np.ones(len(a))
    if kind == "A": return [[(o, (a + s, b + s, c + t)) for s in (0, r)] for t in (0, r)]
    if kind == "B":
        return [[(o, (a + d, b, c))], [(t3 * o, (a, b, c)), (-t3 * o, (a + d, b + d, c)), (-t3 * o, (a + d, b, c + d))],
                [(t3 * o, (a + d, b + d, c + d)), (-t3 * o, (a, b + d, c)), (-t3 * o, (a, b, c + d))], [(o, (a, b + d, c + d))]]

def subtract(O, fn, Z, comp, w):
    n = len(Z)
    i, j = np.nonzero(np.ones((n, n), bool)); z = Z.ravel()
    for strings in comp:
        for f, X in strings:
            for g, Y in strings:
                fn(O, -w * z * f[i] * g[j], tuple(t[i] for t in X), tuple(t[j] for t in Y))

def hamiltonian(r, e0, h, eri):
    O = Op(r); O.c0(np.array([e0]))
    p, q = (t.ravel() for t in np.indices((r, r)))
    for s in (0, r): O.c1(p + s, q + s, h.ravel())
    p, q, a, b = (t.ravel() for t in np.indices((r,) * 4))
    for s in (0, r):
        for t in (0, r): O.c2(p + s, a + t, b + t, q + s, eri.ravel() / 2)     # 1/2 (pq|ab) c+_ps c+_at c_bt c_qs
    return O

def rest(r, e0, h, eri, Zs, Zt, G, F, X, Y, half, more, components="all"):
    """H minus the positive sums. components 'one': only the first component of A and B (then not a spin scalar)."""
    O = hamiltonian(r, e0, h, eri)
    ps = np.stack(np.triu_indices(r), 1); pt = np.stack(np.triu_indices(r, 1), 1); al = np.stack([t.ravel() for t in np.indices((r, r))], 1)
    subtract(O, holes, Zs, comps(r, "S", ps), 1.); subtract(O, holes, Zt, comps(r, "T", pt), 1.)
    subtract(O, moved, G, comps(r, "E", al), .5); subtract(O, moved, F, comps(r, "V", al), .5)
    A, B = comps(r, "A", np.asarray(half)), comps(r, "B", np.asarray(more))
    if components == "one": A, B, wa, wb = A[:1], B[:1], 1., 1.
    else: wa, wb = .5, .25
    subtract(O, triple, X[r:, r:], A, wa); subtract(O, triple, Y, B, wb)
    for t in range(len(A)):
        O.c0(-wa * np.diag(X[:r, :r]))
        i, j = (k.ravel() for k in np.indices((r, len(half))))
        for f, S in A[t]: single_triple(O, -2 * wa * X[:r, r:].ravel() * f[j], i + t * r, tuple(k[j] for k in S))
    return O

def twobody(O, N):
    """K with the one-body part folded in: g_ij c+_i c_j = g_ij / (N-1) sum_k c+_i c+_k c_k c_j."""
    P = Op(O.r); P.K = O.K.copy(); P.aK = O.aK.copy()
    i, j, k = (t.ravel() for t in np.indices((O.m,) * 3))
    P.c2(i, k, k, j, O.g[i, j] / (N - 1))
    Q = Op(O.r); Q.c2(i, k, k, j, O.ag[i, j] / (N - 1))                         # sizes from the sizes of g, not from |g|
    return P.K, O.aK + Q.aK
