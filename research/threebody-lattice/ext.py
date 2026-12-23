"""Longer-range versions of the field, and the same with plain counts, on top of the features of big.py."""
import os, ctypes as ct, numpy as np
from big import *
xl = ct.CDLL(os.path.join(h, "libext.so"))
def kernels(lat):
    """name -> list of (dx, dy, weight); E kinds come as x and y parts. Ranges: a = nearest, b = diagonal, c = two steps, G = smooth r exp(-r^2/8) up to 4 without the nearest neighbours, for a stripe-wide view"""
    half = lambda d, l: 2 * abs(d) == l; rng = [(a, b) for a in range(-(lat.lx // 2), lat.lx // 2 + 1) for b in range(-4, 5) if 0 < a * a + b * b <= 16 and not (half(a, lat.lx) and a < 0)]; w = {}
    sh = dict(a=lambda r2: r2 == 1, b=lambda r2: r2 == 2, c=lambda r2: r2 == 4, G=lambda r2: r2 > 1); g = lambda k, r2: np.exp(-r2 / 8.) if k == "G" else 1.
    for k, ok in sh.items():
        R = [v for v in rng if ok(v[0] ** 2 + v[1] ** 2)]
        w[k + "x"] = [(a, b, a * g(k, a * a + b * b)) for a, b in R if a and not half(a, lat.lx)]; w[k + "y"] = [(a, b, b * g(k, a * a + b * b)) for a, b in R if b]; w[k + "0"] = [(a, b, g(k, a * a + b * b)) for a, b in R]
    return w
def spec(lat, ranges=("ab", "bb", "ac", "cc", "aG", "GG")):
    W = kernels(lat); L = lat.L; S = lambda a, b: ((lat.x + a) % lat.lx) * lat.ly + (lat.y + b) % lat.ly; ks = list(W); Rm = max(map(len, W.values())); src, cnt, nb, ce, wt = [], [], [], [], []; fid = {}
    for A, a in (("q", 0), ("s", 1), ("p", 2)):
        for k in ks:
            fid[A + k] = len(src); src.append(a); cnt.append(len(W[k])); n = np.zeros((L, Rm), np.int32); c = n.copy(); t = np.zeros(Rm)
            for z, (x, y, v) in enumerate(W[k]): n[:, z] = S(x, y); c[:, z] = S(-x, -y); t[z] = v
            nb.append(n); ce.append(c); wt.append(t)
    term, names = [], []
    for ch, parts in (("E", "xy"), ("M", "0")):
        for r in ranges:
            for B, b in (("q", 0), ("p", 1)):
                for A in ("qq", "ss", "pp", "qp") + (("pq",) if r[0] != r[1] else ()):
                    for p in parts: term.append((b, fid[A[0] + r[0] + p], fid[A[1] + r[1] + p], len(names)))
                    names.append(f"{ch}{r}{B}:{A}")
    return dict(nf=len(src), R=Rm, src=np.array(src, np.int32), cnt=np.array(cnt, np.int32), nb=np.array(nb, np.int32), ce=np.array(ce, np.int32), wt=np.array(wt), stag=((-1) ** (lat.x + lat.y)).astype(np.int8), term=np.array(term, np.int32), names=names)
def hopptr(lat, conf):
    n = np.zeros(len(conf), np.int64)
    for d in range(4):
        t = conf[:, lat.nn[:, d]]; n += ((conf & 1) & ~t & 1).sum(1) + ((conf >> 1 & 1) & ~(t >> 1) & 1).sum(1)
    return np.concatenate([[0], np.cumsum(n)]).astype(np.int64)
def xcall(lat, e, conf, r, lam=None, ptr=None):
    n, K = len(conf), len(e["names"]); O = np.zeros((n, K)); D_ = np.zeros((n, K)); nl = 0 if lam is None else len(lam); out = np.zeros((int(ptr[-1]), nl), np.float32) if nl else None; lam = np.ascontiguousarray(lam) if nl else None
    xl.ext(C(lat.L), P(lat.nn), C(e["nf"]), C(e["R"]), P(e["src"]), P(e["cnt"]), P(e["nb"]), P(e["ce"]), P(e["wt"]), P(e["stag"]), C(len(e["term"])), P(e["term"]), C(K), C(n), P(conf), P(r), P(O), P(D_), C(nl), P(lam), P(out), P(ptr)); return O, D_, out
def hopj(lat, g, U, conf, lam, ptr): lam = np.ascontiguousarray(lam); out = np.zeros((int(ptr[-1]), len(lam)), np.float32); lib.hopj(*gargs(lat, g, U), C(len(conf)), P(conf), C(len(lam)), P(lam), P(out), P(ptr)); return out
def hopterms(lat, conf, r): # kinetic terms in hop order
    t = np.stack([lat.nn[:, d] for d in range(4) for _ in (0, 1)], 1); bit = np.array([1, 2] * 4, np.int8); m = ((conf[:, :, None] & bit) > 0) & ((conf[:, t] & bit) == 0); return r.reshape(len(conf), lat.L, 8)[m]
