"""pack.py state.npz folder GENS LX LY: verifier package of P psi; the host state of research/hubbard-paired-response plus the sum over the group."""
import sys, os, shutil, subprocess, numpy as np
from sym import Sym; from projfit import elements
st, out, gens = sys.argv[1:4]; X, Y = map(int, sys.argv[4:6]); S = Sym(st); G = elements(S, gens); subprocess.run([sys.executable, "make.py", st, out, str(X), str(Y)], check=True); l = S.g.lat; q = np.arange(S.L) if (S.g.lx, S.g.ly) == (X, Y) else l.y * Y + l.x; o = np.argsort(q)      # q[own site] = listed site
f = os.path.join(out, "state.npz"); d = dict(np.load(f)); assert not any(g[1] for g in G); d["sym_perm"] = np.array([q[g[0][o]] for g in G], np.int32); d["sym_char"] = np.array([g[2] for g in G]); np.savez(f, **d)
h = open(os.path.join(out, "host_state.py")).read(); a = h.index("    def logpsi(x, _keep=keep):"); b = h.index("    def stats():")
new = '''    # P psi(x) = sum_g chi_g s_g(x) psi(g x): g moves site i to perm[g, i], s_g puts the moved electrons of each spin back in order (parity of the pairs that change order).
    # Every g keeps its own handle, so that the incremental updates of host.cpp see one chain each.
    perm, char = d["sym_perm"].astype(int), d["sym_char"].astype(float); assert (perm[0] == np.arange(L)).all()
    hs = [h] + [VP(lib.host_new(ctypes.byref(p), VP(ptr(d["F"], np.float64)), ctypes.byref(r), VP(ptr(d["coef"], np.float64)), D(float(d["c0"])))) for _ in perm[1:]]
    inv = [np.triu(q[:, None] > q[None], 1).astype(np.float32) for q in perm]
    def logpsi(x, _keep=keep):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); xf = x.astype(np.float32); l = np.empty((len(perm), len(x))); s = l.copy(); out = np.empty((len(x), 2))
        for k, (q, c, t, hk) in enumerate(zip(perm, char, inv, hs)):
            y = np.zeros_like(x); y[:, q] = x[:, :L]; y[:, L + q] = x[:, L:]; y = np.ascontiguousarray(y)
            lib.host_logpsi(hk, ctypes.c_int64(len(x)), y.ctypes.data_as(VP), out.ctypes.data_as(VP)); l[k] = out[:, 0]
            n = sum(((z @ t) * z).sum(1) for z in (xf[:, :L], xf[:, L:])); s[k] = c * np.where(out[:, 1] > 1, -1.0, 1.0) * (1 - 2 * (np.rint(n).astype(np.int64) & 1))
        m = l.max(0); m = np.where(np.isfinite(m), m, 0.0); v = (s * np.exp(l - m)).sum(0)
        with np.errstate(divide="ignore"): return m + np.log(np.abs(v) / len(perm)) + 1j * np.where(v < 0, np.pi, 0.0)
'''
open(os.path.join(out, "host_state.py"), "w").write(h[:a] + new + h[b:])
# configs.npz: log P psi of the averaged state from scratch, by the research engine
x = S.d["x"][:48].astype(np.int8); L = S.L; a = 0; l0 = S.psi(x, False)[0]
for p, fl, c, _ in G: y, sg = S.apply(p, fl, x); lp, s_, _ = S.psi(y, False); a = a + c * sg * s_ * np.exp(lp - l0)
def order(c): r = np.concatenate([q[np.flatnonzero(c & 1)], L + q[np.flatnonzero(c >> 1)]]); return (-1) ** (sum((r[i + 1:] < r[i]).sum() for i in range(len(r))))
sign = np.sign(a) * np.array([order(c) for c in x]); y = np.empty_like(x); y[:, q] = x; np.savez(os.path.join(out, "configs.npz"), x=np.concatenate([y >> 1, y & 1], 1).astype(np.int8), logpsi=l0 + np.log(np.abs(a) / len(G)) + 1j * np.where(sign < 0, np.pi, 0.0))
