"""Search for the operators X_j, the temperature T and the matrix L of the entropy certificate (single precision; nothing here is trusted).
    python search.py n=16 J2=0 T=.07 save=s16.pkl rounds=5                      first a few rounds from scratch
    python search.py n=16 J2=0 start=s16.pkl hold=9 save=s16.pkl rounds=40      then restart with a better metric; T moves after `hold` rounds
    python store.py s16.pkl c16_J2_0.npz                                        whole numbers for ../../lower/entropy/floor.py
All unknowns move together, with Anderson acceleration:
    L <- ln rho_B,   X_j <- X_j + a T (ln rho_R - ln rho_h(R)),   ln T <- ln T - b (S(rho_C) - S(rho_B)).
With exchange.so (see ../../lower/entropy/README.md) and OMP_WAIT_POLICY=PASSIVE a round of 16 sites takes 6 s on 4 cores, without it 24 s; 30 to 40
rounds.  18 sites: 3 minutes a round and 8 GB.  The value printed is that of the unproved fixed point; floor.py gives about 0.00005 less.
"""
import math, os, pickle, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lower', 'entropy'))
import numpy as np
import floor as F

f32 = np.float32

def orthonormal(Y, k=2):
    for _ in range(k): R = np.linalg.cholesky(Y.T@Y); Y = np.linalg.solve(R, Y.T).T
    return np.ascontiguousarray(Y)

class Search:
    def __init__(s, log):
        N = len(F.SITES); s.N = N; s.R = F.paths(N); s.B = F.paths(N-1); s.log = log; s.blocks = []; s.U = []; rng = np.random.default_rng(0)
        wr = F.moved(F.SITES, F.turn); wm = F.moved(F.SITES, F.mirror); ap = s.R.apply
        for S, n in s.R.dim.items():
            tot = 0
            for kind in range(3):          # symmetric, antisymmetric, and the mirror-even partner of the pair of dimension 2
                def P(V):
                    x = ap(wr, S, V); y = ap(wr, S, x); Y = (V+x+y)/3 if kind < 2 else (2*V-x-y)/3; z = ap(wm, S, Y); return (Y-z)/2 if kind == 1 else (Y+z)/2
                d = s.count(S, kind)
                if d == 0: continue
                Y = orthonormal(P(rng.normal(size=(n, d)))); Y = orthonormal(P(Y), 1); L = [Y.astype(f32)]
                if kind == 2: L.append(((ap(wr, S, Y)+Y/2)*(2/3**.5)).astype(f32))
                s.blocks.append((S, len(L), d)); s.U.append(L); tot += len(L)*d
            assert tot == n
        s.reg = []
        for (R, h), bonds in zip(F.OVERLAPS, F.bonds()):
            I = [h(p) for p in R]; kept = set(I) == set(R); rp = F.paths(len(R)); H = {}
            for S, n in rp.dim.items():
                e = np.eye(n); H[S] = np.zeros((n, n))
                for p, q, w in bonds: o = list(range(len(R))); i, j = R.index(p), R.index(q); o[i], o[j] = j, i; H[S] += float(w)*(.5*rp.apply(F.word(o), S, e)-.25*e)
            D = {S: rp.apply(F.moved(R, h), S, np.eye(n)) for S, n in rp.dim.items()} if kept else None
            copies = len({frozenset(f(p) for p in R) for f in F.MOVES}) if kept else 3
            s.reg.append(dict(R=R, I=I, kept=kept, rp=rp, H=H, D=D, wa=F.front(R), wb=None if kept else F.front(I), copies=copies))
        log('basis done, largest block', max(b[2] for b in s.blocks))
    def count(s, S, kind):
        """Multiplicities from the characters of the six symmetries."""
        N = s.N; k = (N-S)//2; cyc = lambda f: tuple(len(o) for o in {frozenset([p, f(p), f(f(p))]) for p in F.SITES})
        def fixed(cy, k):
            p = [1]+[0]*k
            for l in cy: p = [p[i]+(p[i-l] if i >= l else 0) for i in range(k+1)]
            return p[k]
        a, b, c = (fixed(q, k)-(fixed(q, k-1) if k else 0) for q in ((1,)*N, cyc(F.turn), cyc(F.mirror))); return ((a+2*b+3*c)//6, (a+2*b-3*c)//6, (a-b)//3)[kind]
    def exponent(s, X, L, T):
        """Blocks of -K/T + average of L."""
        ops = []
        for r, x in zip(s.reg, X):
            ops.append((r['rp'], r['wa'], {S: (-(x[S]+r['H'][S])/T).astype(f32) for S in x}))
            if not r['kept']: ops.append((r['rp'], r['wb'], {S: (x[S]/T).astype(f32) for S in x}))
        out = []
        for (S, g, d), us in zip(s.blocks, s.U):
            Z = 0.
            for u in us:
                W = np.zeros_like(u)
                if L is not None:
                    for q, l in s.R.cut(s.N-1)[S]: np.matmul(L[q], u[l], out=W[l])
                for rp, w, x in ops:
                    v = s.R.apply(w, S, u); Y = np.empty_like(v)
                    for q, l in s.R.cut(rp.N)[S]: np.matmul(x[q], v[l], out=Y[l])
                    W += s.R.apply(w[::-1], S, Y)
                Z = Z+u.T@W
            out.append((Z+Z.T)*f32(.5/g))
        return out
    def marginals(s, E, z, cut=1e-9):
        """Density matrices on B and on both sides of every overlap."""
        zero = lambda rp: {q: np.zeros((n, n), f32) for q, n in rp.dim.items()}; RB = zero(s.B); M = [[zero(r['rp'])]+([] if r['kept'] else [zero(r['rp'])]) for r in s.reg]
        for (S, g, d), us, (w, V) in zip(s.blocks, s.U, E):
            j = int(np.searchsorted(w, z+math.log(cut)))
            if j == d: continue
            f = V[:, j:]*np.exp((w[j:].astype(float)-z)/2).astype(f32)
            for u in us:
                G = u@f
                for q, l in s.R.cut(s.N-1)[S]: RB[q] += f32((S+1)/(q+1))*(G[l]@G[l].T)
                for r, m in zip(s.reg, M):
                    for w_, o in zip((r['wa'], r['wb']), m):
                        Y = s.R.apply(w_, S, G)
                        for q, l in s.R.cut(r['rp'].N)[S]: o[q] += f32((S+1)/(q+1))*(Y[l]@Y[l].T)
        return RB, M
    def run(s, X, L, T, rounds, save, hold=0, memory=5, a=.15, b=8., clip=1e-6, cold=24.):
        lt = math.log(T); hist = []; W0 = None; X = X or [{q: np.zeros((n, n)) for q, n in r['rp'].dim.items()} for r in s.reg]; rng = np.random.default_rng(3); t0 = time.time()
        for k in range(1, rounds+1):
            T = math.exp(lt); A = s.exponent(X, L, T) if L is not None else s.exponent(X, None, 1/cold); E = [np.linalg.eigh(x) for x in A]; del A; top = max(float(w[-1]) for w, _ in E)
            z = top+math.log(sum((S+1)*g*np.exp(w.astype(float)-top).sum() for (w, _), (S, g, _) in zip(E, s.blocks)))
            SC = -sum((S+1)*g*float(((w-z)*np.exp(w.astype(float)-z)).sum()) for (w, _), (S, g, _) in zip(E, s.blocks)); RB, M = s.marginals(E, z); del E
            ev = {q: np.linalg.eigh(RB.pop(q)) for q in list(RB)}; mx = max(float(w[-1]) for w, _ in ev.values())
            for q, (w, v) in ev.items(): p = w[w > 0].astype(float); SC += (q+1)*float((p*np.log(p)).sum())          # now S(C) - S(B)
            if W0 is None:          # metric for the acceleration: fourth roots of the density matrices, applied to a random sketch
                W0 = dict(h={q: ((q+1)**.25*np.maximum(w.astype(float), clip*mx)**.25, v) for q, (w, v) in ev.items()}, X=[]); W0['o'] = {}
                for q, (h, v) in W0['h'].items(): n = len(h); O = np.eye(n, dtype=f32) if n <= 256 else rng.normal(size=(n, 256)).astype(f32)/16; W0['o'][q] = v@(h.astype(f32)[:, None]*(v.T@O))
            new = {q: (v*np.log(np.maximum(w.astype(float), clip*mx)).astype(f32))@v.T for q, (w, v) in ev.items()}; del ev
            if L is None: L = new; s.log(f'{k:3d} {time.time()-t0:6.0f} s first L'); continue
            vec = []; dX = []; miss = []
            for j, (r, m) in enumerate(zip(s.reg, M)):
                er = [{q: np.linalg.eigh(x.astype(float)) for q, x in o.items()} for o in m]; mr = max(w[-1] for w, _ in er[0].values()); ln = [{q: (v*np.log(np.maximum(w, 1e-7*mr)))@v.T for q, (w, v) in e.items()} for e in er]; res = {}; g1 = 0.
                if len(W0['X']) <= j: W0['X'].append({q: (q+1)**.25*(v*np.maximum(w, 1e-12)**.25)@v.T/(T*r['copies']*2)**.5 for q, (w, v) in er[0].items()})
                for q in ln[0]:
                    if r['kept']: D = r['D'][q]; d = 2*(ln[0][q]-D@ln[0][q]@D.T); x = m[0][q]-D@m[0][q]@D.T
                    else: d = ln[0][q]-ln[1][q]; x = m[0][q]-m[1][q]
                    res[q] = a*r['copies']*T*d; g1 += (q+1)*float((x.astype(float)**2).sum()); w = W0['X'][j][q]; vec.append((w@res[q]@w).ravel().astype(f32))
                miss.append(g1**.5); dX.append(res)
            pk = {}
            for q in L:          # L and its change share one matrix (lower and upper triangle) to save memory
                D = new.pop(q)-L[q]; h, v = W0['h'][q]; vec.append((v@(h.astype(f32)[:, None]*(v.T@(D@W0['o'][q])))).ravel()); pk[q] = (np.tril(L[q], -1)+np.triu(D, 1), L[q].diagonal().copy(), D.diagonal().copy()); L[q] = None
            dt = -b*SC if k > hold else 0.; vec.append(np.array([dt*.1], f32)); vec = np.concatenate(vec); size = float(np.linalg.norm(vec)); hist = (hist+[(X, dX, pk, lt, dt, vec)])[-memory:]
            G = np.array([[float(np.dot(x[5], y[5])) for x in hist] for y in hist]); G += 1e-8*np.trace(G)/len(G)*np.eye(len(G)); c = np.linalg.solve(G, np.ones(len(G))); c /= c.sum()
            if abs(c).max() > 30: hist = hist[-2:]; c = np.array([0., 1.])[-len(hist):]
            value = -T*z; lt = min(max(float(sum(ci*(h[3]+h[4]) for ci, h in zip(c, hist))), lt-.15), lt+.15)
            X = [{q: sum(ci*(h[0][j][q]+h[1][j][q]) for ci, h in zip(c, hist)) for q in X[j]} for j in range(len(X))]
            for r, x in zip(s.reg, X):
                for q in x: v = (x[q]+x[q].T)/2; x[q] = (v-r['D'][q]@v@r['D'][q].T)/2 if r['kept'] else v
            for q in pk:
                y = sum(f32(ci)*h[2][q][0] for ci, h in zip(c, hist)); d = sum(f32(ci)*(h[2][q][1]+h[2][q][2]) for ci, h in zip(c, hist)); y = np.tril(y, -1)+np.triu(y, 1).T; y += y.T; i = np.arange(len(y)); y[i, i] = d; L[q] = y
            s.log(f'{k:3d} {time.time()-t0:6.0f} s value {value:.6f} T {T:.5f} S(c|B) {SC:+.5f} mismatch of the marginals '+' '.join('%.1e' % x for x in miss)+f' step {size:.1e}')
            pickle.dump(dict(P=list(F.SITES), over=[(r['R'], r['I'], r['kept']) for r in s.reg], X=X, L=L, T=math.exp(lt), value=value, S=SC, J2=float(F.J2)), open(save+'.tmp', 'wb'), protocol=5); os.replace(save+'.tmp', save)

if __name__ == '__main__':
    arg = dict(x.split('=') for x in sys.argv[1:]); F.use(*F.CLUSTERS[int(arg.get('n', 16))]); F.J2 = F.Fraction(arg.get('J2', '0')).limit_denominator(64); X = L = None; T = float(arg.get('T', .07))
    if 'start' in arg: q = pickle.load(open(arg['start'], 'rb')); assert [tuple(p) for p in q['P']] == F.SITES; X, L = q['X'], q['L']; T = float(arg.get('T', q['T']))
    Search(lambda *x: print(*x, flush=True)).run(X, L, T, int(arg.get('rounds', 20)), arg.get('save', 'state.pkl'), int(arg.get('hold', 0)))
