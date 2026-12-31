"""cpack.py state.npz folder w0,w1,..: verifier package of sum_s w_s psi(T_s x), psi with response and H term, T_s the shift by s sites across the stripes"""
import sys, os, subprocess, numpy as np
from sym import Sym
st, out = sys.argv[1:3]; w = [float(v) for v in sys.argv[3].split(",")]; S = Sym(st); G = [(S.perm(0, j), v) for j, v in enumerate(w) if v]; subprocess.run([sys.executable, "emake.py", st, out, str(S.g.lx), str(S.g.ly)], check=True)
f = os.path.join(out, "state.npz"); d = dict(np.load(f)); d["sym_perm"] = np.array([g[0] for g in G], np.int32); d["sym_char"] = np.array([g[1] for g in G]) / np.sum([g[1] for g in G]); np.savez_compressed(f, **d)
h = open(os.path.join(out, "host_state.py")).read(); a = h.index("    def logpsi(x, _keep=keep):"); b = h.index("    def stats():")
new = '''    # Psi(x) = sum_s w_s sg_s(x) psi(T_s x): T_s moves site i to perm[s, i], sg_s puts the moved electrons of each spin back in order (parity of the pairs that change order).
    perm, char = d["sym_perm"].astype(int), d["sym_char"].astype(float); inv = [np.triu(q[:, None] > q[None], 1).astype(np.float32) for q in perm]
    def logpsi(x, _keep=keep):
        x = np.ascontiguousarray(x, np.int8).reshape(-1, 2 * L); xf = x.astype(np.float32); l = np.empty((len(perm), len(x))); s = l.copy(); out = np.empty((len(x), 2))
        for k, (q, c, t) in enumerate(zip(perm, char, inv)):
            y = np.zeros_like(x); y[:, q] = x[:, :L]; y[:, L + q] = x[:, L:]; y = np.ascontiguousarray(y)
            lib.host_logpsi(h, ctypes.c_int64(len(x)), y.ctypes.data_as(VP), out.ctypes.data_as(VP)); l[k] = out[:, 0]
            n = sum(((z @ t) * z).sum(1) for z in (xf[:, :L], xf[:, L:])); s[k] = c * np.where(out[:, 1] > 1, -1.0, 1.0) * (1 - 2 * (np.rint(n).astype(np.int64) & 1))
        m = l.max(0); m = np.where(np.isfinite(m), m, 0.0); v = (s * np.exp(l - m)).sum(0)
        with np.errstate(divide="ignore"): return m + np.log(np.abs(v)) + 1j * np.where(v < 0, np.pi, 0.0)
'''
open(os.path.join(out, "host_state.py"), "w").write(h[:a] + new + h[b:])
import ppf, prf                                                 # reference amplitudes from the Python side
s = S.st; R = S.R; x = S.d["x"][:48].astype(np.int8); V = []
for p, c in G: q, sg = S.apply(p, 0, x); fe, _, _, l, sn = R.feat(q, h=False); a = float(S.d["c0"]) + fe @ S.d["coef"] + float(S.d["ce"]) * s.evaluate(q)[0]; V.append((l, sg * sn * a * c / np.sum([g[1] for g in G])))
l = np.array([v[0] for v in V]); m = l.max(0); v = (np.array([v[1] for v in V]) * np.exp(l - m)).sum(0); o = np.array([(-1) ** 0 for _ in x]); np.savez(os.path.join(out, "configs.npz"), x=np.concatenate([x >> 1, x & 1], 1).astype(np.int8), logpsi=m + np.log(abs(v)) + 1j * np.where(v < 0, np.pi, 0.0))
