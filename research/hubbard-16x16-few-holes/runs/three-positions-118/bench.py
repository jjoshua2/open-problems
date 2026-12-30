import sys, time, os, numpy as np, importlib.util
d = sys.argv[1]; sp = importlib.util.spec_from_file_location("hs", d + "/host_state.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); f = m.build("118s/state.npz")
z = np.load("118s/configs.npz"); v = f(z["x"]); w = v - z["logpsi"]; print(d, "ref", np.abs(w.real).max(), np.cos(w.imag).min())
n = 64; X = np.load("scr1.npz")["x"][:n]; x = np.concatenate([X & 1, X >> 1], 1).astype(np.int8); L = 256; g = np.random.default_rng(1); nn = [((i // 16) * 16 + (i % 16 + 1) % 16, (i // 16) * 16 + (i % 16 - 1) % 16, (i + 16) % 256, (i - 16) % 256) for i in range(256)]; l = f(x); t = time.time(); k = 0; acc = 0
while time.time() - t < float(sys.argv[2]):
    y = x.copy()
    for r in range(n):
        o = g.choice(np.flatnonzero(x[r])); s, i = divmod(o, L); j = s * L + nn[i][g.integers(4)]
        if not y[r, j]: y[r, o], y[r, j] = 0, 1
    q = f(y); a = g.random(n) < np.exp(2 * (q.real - l.real)); x[a], l[a] = y[a], q[a]; k += 1; acc += a.mean()
print(d, "ms a step", 1e3 * (time.time() - t) / k, "acc", acc / k, "end drift", np.abs(m.build("118s/state.npz")(x).real - l.real).max())
