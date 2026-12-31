"""Sum of a finished state over lattice symmetries. H commutes with every g, so E = sum_g chi_g <v_g e_g> / sum_g chi_g <v_g>, v_g(x) = psi(gx)/psi(x), e_g = E_loc(gx), over |psi|^2."""
import ctypes, sys, time, numpy as np, ppf, prf, hubbf as H
def resp(st, d):
    """the response engine with the range that the stored coefficients have"""
    R = prf.Resp(st); return R if len(d["coef"]) == R.P else prf.Resp(st, rmax=2)
class Sym:
    def __init__(s, path):
        s.st, s.d = ppf.load(path); s.g = s.st.geo; s.R = resp(s.st, s.d) if "coef" in s.d else None; s.L = s.g.L
        if s.R: s.C, s.c0 = s.d["coef"], float(s.d["c0"])
    def psi(s, c, eloc=True):
        """log|psi|, sign, local energy"""
        if s.R is None: e, l, sg, _, bad = s.st.evaluate(c, eloc=eloc); assert not bad; return l, sg.astype(float), e
        n = len(c); c = np.ascontiguousarray(c, np.int8); C_ = np.ascontiguousarray(s.C, np.float64); e = np.zeros(n) if eloc else None; l = np.zeros(n); sg = np.zeros(n, np.int32); p = s.st.b.pars(); P = H.P
        bad = prf.lib.wval(ctypes.byref(p), P(s.st.F), ctypes.byref(s.R.p), P(C_), prf.D(s.c0), prf.C(n), P(c), P(e), P(l), P(sg)); assert not bad, bad; return l, sg.astype(float), e
    def perm(s, dx, dy, a=0):
        """site map i -> g(i); a: bit 0 x -> -x, bit 1 y -> -y, bit 2 swap x and y"""
        g = s.g; x, y = g.lat.x, g.lat.y
        if a & 1: x = -x
        if a & 2: y = -y
        if a & 4: x, y = y, x
        return ((x + dx) % g.lx) * g.ly + (y + dy) % g.ly
    @staticmethod
    def apply(p, flip, c):
        """configuration g c and the sign of putting its electrons back in order"""
        q = np.zeros_like(c); q[:, p] = c; sg = np.ones(len(c))
        for t in (1, 2):
            for k in range(len(c)):
                z = p[np.flatnonzero(c[k] & t)]; seen = np.argsort(z); par = 0; vis = np.zeros(len(z), bool)
                for i in range(len(z)):
                    if not vis[i]:
                        j = i; n = 0
                        while not vis[j]: vis[j] = True; j = seen[j]; n += 1
                        par ^= (n - 1) & 1
                if par: sg[k] = -sg[k]
        if flip: q = np.array([0, 2, 1, 3], np.int8)[q]      # the overall sign (-1)^(N_up N_dn) is a constant
        return q, sg
    def sample(s, nc, burn, ns, thin, seed=1):
        x = s.d["x"][:nc].astype(np.int8).copy(); r = H.seeds(nc, seed); out = []
        for k in range(ns + 1):
            n = burn if k == 0 else thin
            if s.R: s.R.run(s.C, s.c0, x, r, burn=n, ns=0, eloc=False)
            else: s.st.run(x, r, burn=n, ns=0, eloc=False)
            if k: out.append(x.copy())
        s.rng = r; return np.array(out)
    def more(s, x, thin):
        x = x.copy(); s.R.run(s.C, s.c0, x, s.rng, burn=thin, ns=0, eloc=False); return x
if __name__ == "__main__":
    S = Sym(sys.argv[1]); nc, burn = int(sys.argv[2]), int(sys.argv[3]); t = time.time(); x = S.sample(nc, burn, 1, 3)[0]; l0, s0, e0 = S.psi(x); g = S.g; print("E", e0.mean() / S.L, "+-", e0.std() / nc ** .5 / S.L, "var/L", e0.var() / S.L, "t", round(time.time() - t, 1), flush=True)
    def show(name, p, f=0): q, sg = S.apply(p, f, x); l, s, e = S.psi(q); v = sg * s * s0 * np.exp(l - l0); print(f"{name:14s} overlap {v.mean():8.4f} +- {v.std() / nc ** .5:.4f}   spread of |v| {np.std(np.log(np.abs(v))):.3f}  E(g) {np.sum(v * e) / v.sum() / S.L:.4f}", flush=True)
    for a, b in ((1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (4, 0), (0, 4)): show(f"T{a},{b}", S.perm(a, b))
    show("flip", S.perm(0, 0), 1); show("T1,0 flip", S.perm(1, 0), 1)
    for a, n in ((1, "x->-x"), (2, "y->-y"), (4, "swap")):
        if a < 4 or g.lx == g.ly: show(n, S.perm(0, 0, a)); 
    print("t", round(time.time() - t, 1))
