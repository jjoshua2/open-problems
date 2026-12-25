"""One number: read E_L halfway along the drift path, chi = -T A(x + drift for T/2).  Scan T on the parent's stored samples."""
import sys, time, numpy as np, fn, dress, base42
N = fn.N; B = "/home/user/banks"
if N == 26: s = fn.load("nodes/params-26_30.npz"); x = np.load(B + "/bankA.npz")["x"][:, 3::12].astype(float)
else: s = base42.state(0); x = np.load(B + "/dress42_0_1_x.npz")["x"][:, ::1]
x = x.reshape(x.shape[0], -1, fn.H); C, M = x.shape[:2]; o, _ = s.ev(x); K = 5e5 / N / 900; print("samples", C * M)
for T in map(float, sys.argv[1].split(",")):
    t = time.time(); tw = dress.settings(o, 2, T * .5e-3); e, a, d = fn.clocks(s, tw + [0, 0], x, nd=8); A, D = a[:, 1] - a[:, 1].mean(), d[:, 1]; f = (A * (e - e.mean())).mean(); g = K * (D**2).sum(1); best = f / g.mean(); r = []
    for u in (T * 1e-3, best): w = np.exp(-2 * u * A).reshape(C, M); h = (e + u * u * g).reshape(C, M); E = e.reshape(C, M); r.append(dress.jack(lambda i: (w[i] * h[i]).sum() / w[i].sum() - E[i].mean(), C) + (w.sum()**2 / (w * w).sum() / w.size,))
    print(f"T {T:4.1f}e-3: gain at t = T {r[0][0]:7.2f} +- {r[0][1]:.2f} ESS {r[0][2]:.2f} | first-order best t {best*1e3:.2f}e-3 gain {r[1][0]:7.2f} +- {r[1][1]:.2f}  [{time.time()-t:.0f}s]", flush=True)
