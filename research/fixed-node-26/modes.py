"""Python side of modes.cpp, plus Gaussian pair terms.  terms(x, widths, words) -> values (M, n), gradients (M, n, 52), names"""
import ctypes, os, subprocess, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); so = D + "/libmodes.so"; N, H = 26, 52; L = np.sqrt(N * np.pi); k = 2 * np.pi / L
if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(D + "/modes.cpp"): subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-fopenmp", "-shared", "-fPIC", "-std=c++17", "-o", so, D + "/modes.cpp"], check=True)
lib = ctypes.CDLL(so); same = (np.arange(N) < 13)[:, None] == (np.arange(N) < 13); off = 1 - np.eye(N)
WORDS = ["f f", "f D f", "f DD f", "f DDD f", "f DDDD f", "tr DD", "tr DDD", "tr DDDD", "f s", "f D s", "f DD s", "s s", "s D s", "s DD s", "f S f", "f S s", "tr DS", "tr SS", "tr DDS", "tr DSS", "site e2", "site e3", "site d2", "site fdf", "site f4"]
def terms(x, widths, words=WORDS):
    x = np.ascontiguousarray(x, float).reshape(-1, H); a = np.asarray(widths, float); n = len(a) * len(words); F = np.empty((len(x), n), np.float32); G = np.empty((len(x), n, H), np.float32); p = lambda q: q.ctypes.data_as(ctypes.c_void_p)
    lib.terms(p(x), len(x), p(a), len(a), ";".join(words).encode(), len(words), p(F), p(G)); return F, G, [f"{w}|{q:g}" for q in a for w in words]
def pairs(x, cen=np.linspace(.6, 3.6, 11), wid=.42):
    X = np.asarray(x, float).reshape(-1, N, 2); Fs, Gs = [], []
    for q in np.array_split(X, max(1, len(X) // 2000)):
        d = q[:, :, None] - q[:, None]; v = 1 - np.cos(k * d); r = np.sqrt((2 * v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2 + np.eye(N)); u = np.sin(k * d) * (1 + v / 3 + 2 * v * v / 15) / k / r[..., None]
        z = (r[..., None] - cen) / wid; b = np.exp(-z * z) * off[..., None]; g = -2 * z / wid * b
        for w in (same, ~same): Fs.append(.5 * (b * w[..., None]).sum((1, 2))); Gs.append(np.einsum("sijf,sijc,ij->sfic", g, u, w, optimize=True).reshape(len(q), -1, H))
    return np.concatenate([np.concatenate(Fs[i::2]) for i in (0, 1)], 1).astype(np.float32), np.concatenate([np.concatenate(Gs[i::2]) for i in (0, 1)], 1).astype(np.float32), ["pair"] * 22
def spectral(x, a, fs=(), hs=(), names=(), info=None):
    """f.g(D).f for (g, g') in fs and Tr h(D) for (h, h') in hs, with exact gradients (divided differences)"""
    x = np.ascontiguousarray(x, float).reshape(-1, H); p = lambda q: q.ctypes.data_as(ctypes.c_void_p); w = ctypes.c_double(a); n = len(fs) + len(hs); Fo, Go = [], []
    for q in np.array_split(x, max(1, len(x) // 500)):
        m = len(q); f = np.empty((m, H)); D = np.empty((m, H, H)); lib.pieces(p(q), m, w, 0, p(f), p(D)); l, Q = np.linalg.eigh(D); y = np.einsum("sab,sa->sb", Q, f); W = np.empty((m, n, H, H)); F = np.empty((m, n)); G = np.empty((m, n, H))
        if info is not None: info.append(l)
        dl = l[:, :, None] - l[:, None]; near = np.abs(dl) < 1e-5; dl = np.where(near, 1., dl)
        for i, (g, g1) in enumerate(fs):
            v = g(l); F[:, i] = (y * y * v).sum(1); mid = g1(.5 * (l[:, :, None] + l[:, None])); W[:, i] = np.where(near, mid, (v[:, :, None] - v[:, None]) / dl) * y[:, :, None] * y[:, None]; G[:, i] = np.einsum("sab,sb->sa", Q, 2 * l * v * y)
        for i, (h, h1) in enumerate(hs, len(fs)): F[:, i] = h(l).sum(1); W[:, i] = h1(l)[:, None] * np.eye(H); G[:, i] = 0
        W = Q[:, None] @ W @ Q[:, None].transpose(0, 1, 3, 2); o = np.empty((m, n, H)); lib.contract(p(q), m, w, 0, n, p(np.ascontiguousarray(W)), p(o)); Fo.append(F.astype(np.float32)); Go.append((G + o).astype(np.float32))
    return np.concatenate(Fo), np.concatenate(Go), list(names)
def bumps(cs, s): return [(lambda l, c=c: np.exp(-.5 * ((l - c) / s)**2), lambda l, c=c: -(l - c) / s**2 * np.exp(-.5 * ((l - c) / s)**2)) for c in cs]
if __name__ == "__main__":
    import time; r = np.random.default_rng(0); x = r.uniform(0, L, (400, H)); u = r.normal(size=H); h = 2e-3
    for fn in (pairs, lambda x: terms(x, [.7, 1.4]), lambda x: spectral(x, 1., bumps([-.5, 0, .5], .4), bumps([0, .5], .4), range(5))):
        t = time.time(); F, G, nm = fn(x); t = time.time() - t; fd = (8 * (fn(x + h * u)[0].astype(float) - fn(x - h * u)[0]) - (fn(x + 2 * h * u)[0].astype(float) - fn(x - 2 * h * u)[0])) / (12 * h); g = G @ u
        print("worst gradient mismatch", np.abs(fd - g).max(0).__truediv__(np.abs(g).std(0)).max().round(5), "us per sample", 1e6 * t / len(x), "terms", len(nm))
