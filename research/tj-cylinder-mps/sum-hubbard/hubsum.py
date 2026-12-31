import numpy as np, ctypes, os
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libhubsum.so')); P = lambda a: ctypes.c_void_p(a.ctypes.data); I6 = ctypes.c_int64
class One:
    def __init__(s, f, U):
        z = np.load(f); m, d = np.ascontiguousarray(z['meta'], np.int32), np.ascontiguousarray(z['data'], np.float32); s.L, s.W, s.Nf = int(z['L']), int(z['W']), int(z['Nf']); s.n = s.L*s.W
        lib.hub_init(s.L, s.W, s.Nf, ctypes.c_double(U), len(m), P(m), P(d), I6(len(d)))
    def logpsi(s, x, cached=False):
        x = np.ascontiguousarray(x, np.int8); a, g = np.empty(len(x)), np.empty(len(x)); lib.hub_logpsi(P(x), I6(len(x)), int(cached), P(a), P(g)); return a, g
    def eloc(s, x): x = np.ascontiguousarray(x, np.int8); e = np.empty(len(x)); lib.hub_eloc(P(x), I6(len(x)), P(e)); return e
    def groups(s, x, at):
        x = np.ascontiguousarray(x, np.int8); at = np.ascontiguousarray(at, np.int64); a, g = np.empty(len(x)), np.empty(len(x)); lib.hub_groups(P(x), P(at), I6(len(at)-1), P(a), P(g)); return a, g
    def act(s, x): x = np.ascontiguousarray(x, np.int8); f, e = np.empty(len(x)), np.empty(len(x)); lib.hub_act(P(x), I6(len(x)), P(f), P(e)); return f, e
class Hub(One):
    """The sum of the state's images, sum over g of chi(g) sign(g, x) psi(g x). STATE.npz also holds perm [m, n] and chi [m]; the zero rule is hub_sym.py's."""
    def __init__(s, f, U):
        super().__init__(f, U); z = np.load(f); s.perm, s.chi = z['perm'], z['chi']; s.m = len(s.chi); s.swap = []
        for g in s.perm: b = np.argsort(g); s.swap.append(((np.arange(s.n)[:, None] < np.arange(s.n)) & (b[:, None] > b[None])).astype(np.float32))
    def images(s, x):                                                # [k m, 2n] in the order image after image, signs [m, k]
        x = np.asarray(x).astype(np.int8); f = x.reshape(-1, 2, s.n).astype(np.float32); n = s.n
        sg = np.array([c*(1-2*(np.rint(((f @ w)*f).sum((1, 2))).astype(np.int64) % 2)) for w, c in zip(s.swap, s.chi)])
        return np.concatenate([np.concatenate([x[:, :n][:, g], x[:, n:][:, g]], 1) for g in s.perm]), sg
    def join(s, l, g, sg):
        f = sg*g.reshape(s.m, -1)*np.exp(l.reshape(s.m, -1)); a = f.sum(0); a = np.where(abs(a) < 1e-14*abs(f).max(0), 0., a); return np.log(abs(a)+1e-300), np.where(a < 0, -1., 1.)
    def logpsi(s, x, cached=False): y, sg = s.images(x); return s.join(*super().logpsi(y, cached), sg)
    def eloc(s, x): y, sg = s.images(x); f, e = s.act(y); f, e = (sg*f.reshape(s.m, -1)).sum(0), (sg*e.reshape(s.m, -1)).sum(0); return np.where(f == 0, 0., e/np.where(f == 0, 1, f))
    def groups(s, x, at):
        y, sg = s.images(x); at = np.asarray(at); k = len(x); return s.join(*super().groups(y, np.concatenate([at[:-1]+i*k for i in range(s.m)]+[[s.m*k]])), sg)
