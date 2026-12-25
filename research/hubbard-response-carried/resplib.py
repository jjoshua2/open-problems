import numpy as np, ctypes, fast, lfit, fit, hubbf as H, pbf, cells as J, os
_l = lambda k: ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), k)); F32, F64, FT = _l("libf2float.so"), _l("libf2double.so"), _l("libfast.so"); FF = _l("libq2float.so")
class Resp(fast.Resp):
    """response of N-04 with the float ratios for sampling and double for everything that is measured"""
    def __init__(s, st, single=True): super().__init__(st, (.4,), 1); s.lib_ = FT
    def run(s, *a, **k): fast.lib = s.lib_; return super().run(*a, **k)
    def feat(s, c): fast.lib = FT; return super().feat(c)
def run32(R, co, c0, x, r, ns, thin):
    """chains in double, local energies in single precision with a double check of those that stand out (Q-10's run32)"""
    oc, _, ol, i = R.run(co, c0, x, r, ns=ns, thin=thin, eloc=False); X = oc.reshape(-1, oc.shape[2]); lib = R.lib_; g = lambda l, y: (setattr(R, "lib_", l), R.run(co, c0, np.ascontiguousarray(y, np.int8).copy(), H.seeds(len(y), 1), ns=1, thin=0)[1][0])[1]
    e = g(FF, X); m = np.median(e); z = 1.4826 * np.median(abs(e - m)); q = np.flatnonzero(~(abs(e - m) < 4 * z)); e[q] = g(lib, X[q]) if len(q) else e[q]; R.lib_ = lib; return oc, e.reshape(oc.shape[:2]), ol, i
def labels(ncl): lab, n = lfit.groups(1, ncl, ch=lfit.NM, pos=True); return lab.reshape(ncl, 6, 128)[:, :3].ravel(), n
def sample(st, chunks, seed, x=None, nc=128, burn=200, say=print):
    """features of the response on samples of the anchor"""
    r = H.seeds(nc, seed); x = H.random_conf(st.geo.lat, nc, *st.N, seed) if x is None else x.copy(); st.run(x, r, seeded=False, burn=burn, single=True, eloc=False); R = Resp(st); f, h, e = [], [], []
    for _ in range(chunks): oc, *_ = st.run(x, r, ns=4, thin=3, single=True, eloc=False); a = R.feat(oc.reshape(-1, st.geo.L)); f.append(a[0]); h.append(a[1]); e.append(a[2])
    return np.concatenate(f), np.concatenate(h), np.concatenate(e), x
def linear(F, Hh, e, L, reg=.03, coef=None, ncl=4, say=print):
    """best response for fixed anchor: all numbers, or one factor on given numbers. returns coef, c0 and prints the held-out gain"""
    if coef is None: lab, n = labels(ncl); A, B = fit.reduce(F, lab, n), fit.reduce(Hh, lab, n); back = lambda c: np.where(lab >= 0, c[np.maximum(lab, 0)], 0.0)
    else: A, B = (F @ coef)[:, None].astype(float), (Hh @ coef)[:, None].astype(float); back = lambda c: c[0] * coef; reg = 1e-4
    ch = np.arange(len(e)) % 128; g, s, w = fit.cv(A, B, e, ch, [reg]); mu, (c,) = fit.solve(A, B, e, [reg]); say(f"linear fit on {len(e)} samples: anchor {e.mean() / L:.5f}, held-out gain {g[0] * fit.L / L:+.5f} +- {s[0] * fit.L / L:.5f}, weight share {w[0]:.2f}, numbers {A.shape[1]}" + ("" if coef is None else f", factor {c[0]:.3f}")); return back(c), 1 - mu @ c
