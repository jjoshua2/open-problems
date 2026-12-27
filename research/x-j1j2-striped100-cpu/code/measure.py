"""Direct measurement of the two-step state Psi = psi (1 - t (E-m) + s (W-w+(E-m)^2)).
python measure.py two.npz seed samples_per_chain [chains] [out.npy]"""
import sys, time, numpy as np, jas
z = np.load(sys.argv[1]); seed = int(sys.argv[2]); n = int(sys.argv[3]); C = int(sys.argv[4]) if len(sys.argv) > 4 else 32
L, J2, orient = int(z["L"]), float(z["J2"]), int(z["orient"]); N = L * L
t, m, s, w = float(z["t"]), float(z["m"]), float(z["s"]), float(z["w"])
jm = jas.Jas(L, J2, orient); jm.setv(z["V"])
x = np.concatenate([z["x"]] * (C // len(z["x"]) + 1))[:C]
t0 = time.time()
x, xs, o, f, a = jm.sample(x, seed, 150, n, 4, 1, (t, m, s, w))
X = xs.reshape(-1, N)
bi, bj, J = jm.b[:, 0], jm.b[:, 1], jm.J; NB = len(J)
def F_of(E, W):
    u = E - m; return 1 - t * u + s * (W - w + u * u)
EL = np.empty(len(X)); Fs = np.empty(len(X))
B = 200
for k0 in range(0, len(X), B):
    Xb = X[k0:k0 + B]; S = len(Xb)
    ob, rb = jm.evaluate(Xb, True)
    F0 = F_of(ob[:, 0], ob[:, 1])
    acc = np.zeros(S)
    diag = (np.where(Xb[:, bi] == Xb[:, bj], 1, -1) * J / 4).sum(1)
    for b in range(NB):
        anti = Xb[:, bi[b]] != Xb[:, bj[b]]
        if not anti.any(): continue
        T = Xb.copy(); T[anti, bi[b]] *= -1; T[anti, bj[b]] *= -1
        on, _ = jm.evaluate(T[anti], True)
        acc[anti] += 0.5 * J[b] * rb[anti, b] * F_of(on[:, 0], on[:, 1])
    EL[k0:k0 + S] = (diag * F0 + acc) / F0
    Fs[k0:k0 + S] = F0
e = EL.reshape(C, n) / N
cm = e.mean(1); mean = cm.mean(); se = cm.std(ddof=1) / np.sqrt(C)
# Hill index on the upper tail of |E_L - median| (largest 5%)
d = np.abs(EL - np.median(EL)); d = np.sort(d)[::-1]; k = max(10, len(d) // 20)
hill = 1 / np.mean(np.log(d[:k] / d[k]))
half = lambda y: "%.6f(%.6f)" % (y.mean(1).mean(), y.mean(1).std(ddof=1) / np.sqrt(y.shape[0]))
print("seed %d  E/N %.6f(%.6f)  chains %d x %d  halves %s %s  stored-start %s random-start n/a  minF %.3g  frac F<0 %.4f  Hill %.2f  acc %.3f  %ds" % (
    seed, mean, se, C, n, half(e[:, :n // 2]), half(e[:, n // 2:]), half(e), np.abs(Fs).min(), (Fs < 0).mean(), hill, a.mean(), time.time() - t0), flush=True)
if len(sys.argv) > 5: np.save(sys.argv[5], e)
