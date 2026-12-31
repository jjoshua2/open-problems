"""paired screen of the sum over stripe positions on samples of the parent: scr.py out.npz seed rounds.  resumable, one save a round (128 chains x 8)"""
import sys, os, time, numpy as np
sys.path.insert(0, "/home/claude/rs"); sys.path.insert(1, "/home/claude/rs/pkg/220n")
import hubbf as H, pbf, resplib as Q, host_state as HS
out, seed, rounds = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); SH = [0, 1, -1, 2, -2]
st, d = pbf.load("/home/claude/rs/r/g176.npz"); co, c0 = d["coef"], float(d["c0"]); g = st.geo; L = g.L; R = Q.Resp(st, single=False); os.environ["QMBL_STATE_BACKEND"] = "cpp"; hosts = HS.build("/home/claude/rs/pkg/220n/state.npz")
xs, ys = g.lat.x, g.lat.y
def shift(X, b):
    m = xs * g.ly + (ys + b) % g.ly; Y = np.zeros_like(X); Y[:, m] = X; c = X.reshape(-1, g.lx, g.ly); k = b % g.ly; s = np.zeros(len(X), int)
    for t in (1, 2): o = (c & t) > 0; s += (o[..., g.ly - k:].sum(-1) * o[..., :g.ly - k].sum(-1)).sum(-1)
    return np.ascontiguousarray(Y), 1 - 2 * (s % 2)
def ev(X):
    y = X.copy(); o = R.run(co, c0, y, H.seeds(len(y), 1), ns=1, thin=0); assert (o[0][0] == X).all()
    z = hosts(np.concatenate([X & 1, X >> 1], 1)); assert np.abs(np.diff(z.real) - np.diff(o[2][0])).max() < 1e-6, np.abs(np.diff(z.real) - np.diff(o[2][0])).max(); return o[2][0], np.sign(np.cos(z.imag)), o[1][0]
if os.path.exists(out): z = np.load(out); x, r, A = z["x"], z["r"], z["A"]
else: x = np.load("/home/claude/rs/r/mg176.npz")["x"].copy(); r = H.seeds(128, seed); R.run(co, c0, x, r, burn=90, eloc=False); A = np.empty((0, 128, len(SH), 2))
def report(A):
    a = A.reshape(-1, 128, len(SH), 2); r_, e = a[..., 0], a[..., 1]; E0 = e[..., 0].mean(); n = a.shape[0] * 128; w = lambda *t: np.array(t)
    s = [f"{n} parent {E0/L:.6f} +- {e[...,0].mean(0).std(ddof=1)/128**.5/L:.6f}"] + [f"S{b:+d} {r_[...,k].mean():.4f}({r_[...,k].mean(0).std(ddof=1)/128**.5:.4f}) dE {(((r_[...,k]*(e[...,k]-E0)).mean()/r_[...,k].mean())/L):+.5f}" for k, b in enumerate(SH) if b]
    for nm, G in (("two", w(2, 1, 1, 0, 0)), ("1,s2,1", w(4, 8**.5, 8**.5, 1, 1)), ("1,1,1", w(3, 2, 2, 1, 1))):
        N, D = (G * r_ * e).sum(-1), (G * r_).sum(-1); E = N.mean() / D.mean(); z = ((N - E * D) / D.mean() - (e[..., 0] - E0)).mean(0) / L; s.append(f"{nm}: gain {(E-E0)/L:+.6f} +- {z.std(ddof=1)/128**.5:.6f}")
    print(" | ".join(s), flush=True)
while len(A) < rounds * 8:
    t = time.time(); oc = R.run(co, c0, x, r, ns=8, thin=3, eloc=False)[0]; X = oc.reshape(-1, L); t1 = time.time(); l0, s0, e0 = ev(X); B = [np.stack([np.ones(len(X)), e0], -1)]
    for b in SH[1:]: Y, p = shift(X, b); l, s, e = ev(Y); B.append(np.stack([np.exp(l - l0) * s * s0 * p, e], -1))
    A = np.concatenate([A, np.stack(B, 1).reshape(8, 128, len(SH), 2)]); np.savez(out + ".tmp.npz", x=x, r=r, A=A); os.replace(out + ".tmp.npz", out); print(f"{t1-t:.0f}s + {time.time()-t1:.0f}s", end=" "); report(A)
