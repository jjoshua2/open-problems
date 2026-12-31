import numpy as np, ctypes, os
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libtjsum.so')); P = lambda a: ctypes.c_void_p(a.ctypes.data); I6 = ctypes.c_int64
def mean(m, n, Ne):                                                # electrons left of each bond, averaged over the kept multiplets
    a = np.zeros(n+1); a[n] = Ne
    for p in range(n):
        q = {(N, j): r for i, N, j, k, j2, r, c in m[m[:, 0] == p].tolist()}; a[p] = sum(N*r for (N, j), r in q.items())/sum(q.values())
    return a
class One:
    def __init__(s, f, J):
        z = np.load(f); m, d = np.ascontiguousarray(z['meta'], np.int32), np.ascontiguousarray(z['data'], np.float32); s.L, s.W, s.Ne = int(z['L']), int(z['W']), int(z['Ne']); o = np.ascontiguousarray(z['order'], np.int32); s.n = s.L*s.W; z0 = mean(m, s.n, s.Ne)
        lib.hub_init(int(z['wrap']), s.L, s.W, s.Ne, ctypes.c_double(J), P(o), P(z0), len(m), P(m), P(d), I6(len(d)))
    def logpsi(s, x, cached=False):
        x = np.ascontiguousarray(x, np.int8); a, g = np.empty(len(x)), np.empty(len(x)); lib.hub_logpsi(P(x), I6(len(x)), int(cached), P(a), P(g)); return a, g
    def eloc(s, x): x = np.ascontiguousarray(x, np.int8); e = np.empty(len(x)); lib.hub_eloc(P(x), I6(len(x)), P(e)); return e
    def groups(s, x, at):
        x = np.ascontiguousarray(x, np.int8); at = np.ascontiguousarray(at, np.int64); a, g = np.empty(len(x)), np.empty(len(x)); lib.hub_groups(P(x), P(at), I6(len(at)-1), P(a), P(g)); return a, g
    def act(s, x): x = np.ascontiguousarray(x, np.int8); f, e = np.empty(len(x)), np.empty(len(x)); lib.hub_act(P(x), I6(len(x)), P(f), P(e)); return f, e
class Hub(One):
    """The sum of the state's images, sum over g of chi(g) sign(g, x) psi(g x). STATE.npz also holds perm [m, n] and chi [m]; the zero rule is tj_sym.py's."""
    def __init__(s, f, J):
        super().__init__(f, J); z = np.load(f); s.perm, s.chi = z['perm'], z['chi']; s.m = len(s.chi); s.swap = []
        for g in s.perm: b = np.argsort(g); s.swap.append(((np.arange(s.n)[:, None] < np.arange(s.n)) & (b[:, None] > b[None])).astype(np.float32))
    def images(s, x):                                                # [k m, 2n] in the order image after image, signs [m, k]
        x = np.asarray(x).astype(np.int8); f = x.reshape(-1, 2, s.n).astype(np.float32); n = s.n
        sg = np.array([c*(1-2*(np.rint(((f @ w)*f).sum((1, 2))).astype(np.int64) % 2)) for w, c in zip(s.swap, s.chi)])
        return np.concatenate([np.concatenate([x[:, :n][:, g], x[:, n:][:, g]], 1) for g in s.perm]), sg
    def join(s, l, g, sg):
        l, g = l.reshape(s.m, -1), g.reshape(s.m, -1); top = l.max(0); a = (sg*g*np.exp(np.maximum(l-top, -700.))).sum(0); no = (top < -600) | (abs(a) < 1e-14)
        return np.where(no, np.minimum(top, -700.), top+np.log(np.where(no, 1, abs(a)))), np.where((a < 0) & ~no, -1., 1.)
    def logpsi(s, x, cached=False): y, sg = s.images(x); return s.join(*super().logpsi(y, cached), sg)
    def eloc(s, x): y, sg = s.images(x); f, e = s.act(y); f, e = (sg*f.reshape(s.m, -1)).sum(0), (sg*e.reshape(s.m, -1)).sum(0); return np.where(f == 0, 0., e/np.where(f == 0, 1, f))
    def groups(s, x, at):
        y, sg = s.images(x); at = np.asarray(at); k = len(x); return s.join(*super().groups(y, np.concatenate([at[:-1]+i*k for i in range(s.m)]+[[s.m*k]])), sg)
