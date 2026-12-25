"""Second check of run.py on the 12 sites of the star around a hexagon, in the full space of 4096 states with plain matrices.  Shared with run.py are only the
random operators X_j and L, written in its basis, and its answer.  Site maps, averages, exponentials, the partial trace and the largest eigenvalue are done again here.
    python check_full_space.py        (numpy, about 2 minutes on 4 cores, 3 GB)"""
import math, os, re
import numpy as np
for v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'): os.environ.pop(v, None)
G = {'__name__': 'run'}          # run.py, with the star in place of its 16 sites: five mirror pairs and two sites on the mirror
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'run.py')).read()
for old, new in ((re.search(r'(?m)^SITES=.*$', src)[0], 'SITES=[(4,-3),(3,-1),(3,-3),(2,-1),(2,-3),(1,-1),(1,-3),(0,-1),(1,-2),(3,-2),(3,-4),(1,0)]'),
                 ('PAIRS=(0,2,4,6,8,10,14)', 'PAIRS=(0,2,4,6,10)'),
                 (re.search(r'(?ms)^OVERLAPS=.*?(?=^PLACE=)', src)[0], 'OVERLAPS=[(SITES[:],[lambda p:(p[0],-2-p[0]-p[1])]),(without((3,-1),(3,-4)),[lambda p:(p[0],-2-p[0]-p[1])]),'
                  '(SITES[:],[lambda p:(p[1]+4,-2-p[0]-p[1]),lambda p:(4-p[0],-4-p[1])]),([(4,-3),(3,-1),(3,-3),(2,-1),(3,-2)],[lambda p:(p[1]+4,-p[0]-p[1])])]\n'),
                 (re.search(r'(?m)^STARTS=.*$', src)[0], 'STARTS=[]'), (re.search(r'(?m)^CLASSES=.*$', src)[0], 'CLASSES=[]')):
    assert src.count(old) == 1; src = src.replace(old, new)
exec(compile(src, 'run.py', 'exec'), G)

class Names:
    def __getattr__(s, k): return G[k]
F = Names()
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
    """run.py's permutations of sites against permutations of tensor factors."""
    st = coupled_states(n); P = F.paths(n); worst = 0.; count = 0
    B = {S: np.array([st[p] for p in v]) for S, v in P.p.items()}
    for b in B.values(): count += b.shape[0]*b.shape[1]
    assert count == 2**n
    for _ in range(8):
        pm = list(rng.permutation(n)); w = F.word(pm); V = rng.normal(size=2**n); V2 = V.reshape((2,)*n).transpose(pm).ravel()
        for S, b in B.items():
            for k in range(S+1): worst = max(worst, abs(P.apply(w, S, (b[:, k]@V)[:, None])[:, 0]-b[:, k]@V2).max())
    print(n, 'sites: permutations agree to %.0e' % worst); assert worst < 1e-12

def compare(T, size_x, size_l):
    sites, over = F.SITES, F.OVERLAPS; n = len(sites); G['SECTORS'] = {S: F.sectors(S) for S in F.paths(n).dim}; assert F.geometry_ok()
    def rnd(k, a): return {S: a*(x+x.T)/2/d**.5 for S, d in F.paths(k).dim.items() for x in [rng.normal(size=(d, d))]}
    X = [rnd(len(R), size_x) for R, _ in over]; L = rnd(n-1, size_l); L = {q: x-q*np.eye(len(x)) for q, x in L.items()}
    A, err = F.exponent(X, T); turned = {q: F.paths(n-1).both([(j, 1) for j in F.PAIRS[:-1]], q, x) for q, x in L.items()}; ev = {q: np.linalg.eigh((x+x.T)/2) for q, x in turned.items()}
    v = F.certify(A, err, T, {q: w for q, (w, _) in ev.items()}, {q: V for q, (_, V) in ev.items()})
    # the same in the full space
    ix = {p: i for i, p in enumerate(sites)}; near = [(p, q) for p in sites for q in sites if (q[0]-p[0], q[1]-p[1]) in ((1, 0), (0, 1), (1, -1))]; assert len(near) == 18
    sx = np.array([[0, 1], [1, 0]])/2; sz = np.diag([.5, -.5]); isy = np.array([[0, 1], [-1, 0]])/2; ss = np.kron(sx, sx)+np.kron(sz, sz)-np.kron(isy, isy); K = np.zeros((2**n, 2**n))
    for p, q in near: K += 2/len(near)*place(ss, [ix[p], ix[q]], n)
    for x, (R, maps) in zip(X, over):          # minus the average over the group that the maps generate, or minus the operator on the image of R
        images = {tuple(R)}
        while {h(p) for p in R for h in maps} == set(R):
            more = images | {tuple(h(p) for p in g) for g in images for h in maps}
            if len(more) == len(images): break
            images = more
        if {h(p) for p in R for h in maps} != set(R): images = {tuple(maps[0](p) for p in R)}
        fx = full(x, len(R)); K += place(fx, [ix[p] for p in R], n)
        for g in images: K -= place(fx, [ix[p] for p in g], n)/len(images)
        print(len(R), 'sites, images:', len(images), end='; ')
    fL = full(L, n-1); M = (-K/T+np.kron(fL, np.eye(2))).reshape((2,)*(2*n)); f = lambda p: (p[0]+p[1]+2, -p[1]-4); o = [ix[f(p)] for p in sites]
    av = (M+M.transpose(o+[n+i for i in o])).reshape(2**n, 2**n)/2
    w, U = np.linalg.eigh((av+av.T)/2); d = 2**(n-1); R = ((U*np.exp(w))@U.T).reshape(d, 2, d, 2).trace(axis1=1, axis2=3); l, V = np.linalg.eigh(fL)
    dl = l[:, None]-l[None]; same = abs(dl) < 1e-7; k = np.where(same, np.exp(-(l[:, None]+l[None])/2), dl/np.where(same, 1., np.exp(l)[:, None]-np.exp(l)[None]))
    v2 = -T*math.log(np.linalg.eigvalsh((V.T@R@V)*k)[-1]); print(f'{n} sites, T {T}: run.py {v:.10f}, full space {v2:.10f}, difference {v2-v:.1e}', flush=True); assert -1e-12 < v2-v < 1e-6

if __name__ == '__main__':
    for n in (4, 7): exchange_test(n)
    compare(.4, .3, .6); compare(.045, .02, 1.5)
    print('OK')
