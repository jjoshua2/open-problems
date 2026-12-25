"""Second check of floor.py on 7 and 10 sites, in the full 2^n-dimensional space with plain matrices.  Shared with floor.py are only the random operators X_j
and L, written in its basis, and its answer.  Site maps, averages, exponentials, the partial trace and the largest eigenvalue are done again here.
    python check_full_space.py        (numpy, under a minute)"""
import math
import numpy as np
import floor as F

rng = np.random.default_rng(5)

def coupled_states(n):
    """{path: array (2S+1, 2^n)}: the states |path, M> from Clebsch-Gordan coefficients, one spin added at a time (first spin = most significant bit)."""
    st = {(0,): np.ones((1, 1))}
    for _ in range(n):
        new = {}
        for p, v in st.items():
            j2 = p[-1]; j = j2/2
            for J2 in (j2+1, j2-1):
                if J2 < 0: continue
                w = np.zeros((J2+1, v.shape[1], 2))
                for K in range(J2+1):
                    M = J2/2-K
                    for s, m in ((0, M), (1, -M)):
                        mj = M-(.5 if s == 0 else -.5)
                        if abs(mj) > j+1e-9: continue
                        c = math.sqrt((j+m+.5)/(2*j+1)) if J2 > j2 else (-1 if s == 0 else 1)*math.sqrt((j-m+.5)/(2*j+1))
                        w[K, :, s] += c*v[int(round(j-mj))]
                new[p+(J2,)] = w.reshape(J2+1, -1)
        st = new
    return st

def full(op, n):
    """Operator given per spin in the path basis -> matrix of the full space."""
    st = coupled_states(n); o = np.zeros((2**n, 2**n))
    for S, v in F.paths(n).p.items():
        B = np.array([st[p] for p in v])
        for k in range(S+1): o += B[:, k].T@op[S]@B[:, k]
    return o

def place(op, pos, n):
    """Operator on len(pos) spins put on the sites pos out of n."""
    k = len(pos); rest = [i for i in range(n) if i not in pos]; r = len(rest); order = [None]*(2*n)
    T = np.multiply.outer(op.reshape((2,)*(2*k)), np.eye(2**r).reshape((2,)*(2*r)))
    for a, p in enumerate(pos): order[p] = a; order[n+p] = k+a
    for a, p in enumerate(rest): order[p] = 2*k+a; order[n+p] = 2*k+r+a
    return T.transpose(order).reshape(2**n, 2**n)

def exchange_test(n):
    """floor.py's permutations of sites against permutations of tensor factors."""
    st = coupled_states(n); P = F.paths(n); worst = 0.; count = 0
    B = {S: np.array([st[p] for p in v]) for S, v in P.p.items()}
    for b in B.values(): count += b.shape[0]*b.shape[1]
    assert count == 2**n
    for _ in range(8):
        pm = list(rng.permutation(n)); w = F.word(pm); V = rng.normal(size=2**n); V2 = V.reshape((2,)*n).transpose(pm).ravel()
        for S, b in B.items():
            for k in range(S+1): worst = max(worst, abs(P.apply(w, S, (b[:, k]@V)[:, None])[:, 0]-b[:, k]@V2).max())
    print(n, 'sites: permutations agree to %.0e' % worst); assert worst < 1e-12

def overlaps(sites, sizes):
    """Regions R = C and h^-1(C) for lattice symmetries h that do not keep C, one per size asked for."""
    st = [(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)]; got = []; want = list(sizes); C = set(sites)
    for tx in (-1, 0, 1):
        for ty in (-1, 0, 1):
            for a in st:
                for b in st:
                    if {(x*a[0]+y*b[0], x*a[1]+y*b[1]) for x, y in st} != set(st): continue
                    f = lambda p, a=a, b=b, tx=tx, ty=ty: (p[0]*a[0]+p[1]*b[0]+tx, p[0]*a[1]+p[1]*b[1]+ty)
                    R = [p for p in sites if f(p) in C]
                    if {f(p) for p in sites} != C and len(R) in want and not any(set(R) == set(q) for q, _ in got): want.remove(len(R)); got.append((R, f))
    return got

def compare(sites, over, T, J2, size_x, size_l):
    F.use(sites, (-1, -1, 1, 0, 0, 0), (1, 1, 0, -1, 0, 0), [], lambda: ([], [])); F.OVERLAPS[:] = over; F.J2 = F.Fraction(J2); n = len(sites); assert F.geometry_ok()
    def rnd(k, a): return {S: a*(x+x.T)/2/d**.5 for S, d in F.paths(k).dim.items() for x in [rng.normal(size=(d, d))]}
    X = [rnd(len(R), size_x) for R, _ in over]; L = rnd(n-1, size_l); L = {q: x-q*np.eye(len(x)) for q, x in L.items()}
    bas = F.Basis(); A, err = F.exponent(bas, X, T); ev = {q: np.linalg.eigh(x) for q, x in L.items()}
    v = F.certify(bas, A, err, T, {q: w for q, (w, _) in ev.items()}, {q: V for q, (_, V) in ev.items()})
    # the same in the full space
    ix = {p: i for i, p in enumerate(sites)}; steps = {(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)}; sym = []
    for a in steps:
        for b in steps:
            f = lambda p, a=a, b=b: (p[0]*a[0]+p[1]*b[0], p[0]*a[1]+p[1]*b[1])
            if {f(p) for p in steps} == steps and {f(p) for p in sites} == set(sites): sym.append(f)
    assert len(sym) == 6
    sx = np.array([[0, 1], [1, 0]])/2; sz = np.diag([.5, -.5]); isy = np.array([[0, 1], [-1, 0]])/2; ss = np.kron(sx, sx)+np.kron(sz, sz)-np.kron(isy, isy); K = np.zeros((2**n, 2**n))
    for J, vec in ((1, ((1, 0), (0, 1), (1, -1))), (J2, ((1, 1), (2, -1), (1, -2)))):
        b = [(p, q) for p in sites for q in sites if (q[0]-p[0], q[1]-p[1]) in vec]
        for p, q in b if J else []: K += 3*J/len(b)*place(ss, [ix[p], ix[q]], n)
    for x, (R, h) in zip(X, over): fx = full(x, len(R)); K += place(fx, [ix[p] for p in R], n)-place(fx, [ix[h(p)] for p in R], n)
    fL = full(L, n-1); M = (-K/T+np.kron(fL, np.eye(2))).reshape((2,)*(2*n)); av = np.zeros((2**n, 2**n))
    for f in sym:
        o = [0]*n
        for i, p in enumerate(sites): o[ix[f(p)]] = i
        av += M.transpose(o+[n+i for i in o]).reshape(2**n, 2**n)/6
    w, U = np.linalg.eigh((av+av.T)/2); d = 2**(n-1); R = ((U*np.exp(w))@U.T).reshape(d, 2, d, 2).trace(axis1=1, axis2=3); l, V = np.linalg.eigh(fL)
    dl = l[:, None]-l[None]; near = abs(dl) < 1e-7; k = np.where(near, np.exp(-(l[:, None]+l[None])/2), dl/np.where(near, 1., np.exp(l)[:, None]-np.exp(l)[None]))
    v2 = -T*math.log(np.linalg.eigvalsh((V.T@R@V)*k)[-1]); print(f'{n} sites, T {T}, J2 {J2}: floor.py {v:.10f}, full space {v2:.10f}, difference {v2-v:.1e}'); assert -1e-12 < v2-v < 1e-6

if __name__ == '__main__':
    for n in (4, 7): exchange_test(n)
    c10 = [(0, 0), (-1, 1), (0, -1), (1, 0), (-1, 0), (1, -1), (0, 1), (-2, 0), (2, -2), (0, 2)]; o = overlaps(c10, (7, 6, 6, 5, 4)); print('overlaps of', [len(R) for R, _ in o], 'sites')
    compare(c10, o, .4, 0, .3, .6); compare(c10, o, .1, .125, .05, 1.5); compare(c10, o, .075, 0, 0., 3.)
    print('OK')
