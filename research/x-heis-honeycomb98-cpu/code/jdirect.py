"""Direct sampling of the two-step state on pair x Jastrow. python jdirect.py host.npz jast.npz t s m w samples_per_chain seed chains out"""
import sys, time, numpy as np, pj, pjrun, pj2, pj3
host, jast, t, s, m, w, n, seed, C, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]), int(sys.argv[9]), sys.argv[10]
f = np.ascontiguousarray(np.load(host)["f"])
v = np.load(jast)["vj"] if jast != "none" else np.zeros(int(pjrun.CLS.max()+1))
cls = pjrun.CLS; BI, BJ = pjrun.BI, pjrun.BJ
rng = np.random.default_rng(seed); np.random.seed(1000+seed)
X = np.array([rng.permutation(np.repeat([1, -1], 49)) for _ in range(C)], np.int8)

def Fpoly(E, W):
    u = E - m; vv = W - w
    return 1 - t*u + s*(vv + u*u)

def logamp(x):
    sg, lg = pj.slogdet(f, x); lg += pj.jast(x, cls, v)
    E, W = pjrun.host_EW(f, x, v)
    F = Fpoly(E, W)
    return lg + np.log(abs(F) + 1e-300), F

def dressed(x):
    E, W = pjrun.host_EW(f, x, v); F0 = Fpoly(E, W)
    M, slot, _, _ = pj2.build_M(f, x)
    tot = 0.0
    for b in range(len(BI)):
        i, j = int(BI[b]), int(BJ[b])
        if x[i] == x[j]:
            tot += 0.25; continue
        tot -= 0.25
        rr = pj2.ratio_M(M, slot, x, i, j) * np.exp(pj3.djast(x, cls, v, i, j))
        y = x.copy(); y[i] = -y[i]; y[j] = -y[j]
        Ey, Wy = pjrun.host_EW(f, y, v)
        tot += 0.5 * rr * Fpoly(Ey, Wy) / F0
    return tot

def sweep(x, la):
    N = 98; acc = 0
    for _ in range(N):
        i = np.random.randint(N); j = np.random.randint(N)
        if x[i] == x[j]: continue
        y = x.copy(); y[i] = -y[i]; y[j] = -y[j]
        lb, F = logamp(y)
        if np.log(np.random.random()) < 2*(lb - la):
            x[:] = y; la = lb; acc += 1
    return la, acc/N

t0 = time.time()
LA = []
for c in range(C):
    la, _ = logamp(X[c])
    for _ in range(30):
        la, _ = sweep(X[c], la)
    LA.append(la)
print("burn", time.time()-t0, flush=True)
outE = np.zeros((C, n)); accs = []
for sidx in range(n):
    for c in range(C):
        for _ in range(2):
            LA[c], a = sweep(X[c], LA[c]); accs.append(a)
        outE[c, sidx] = dressed(X[c])
    if sidx % 5 == 4:
        cm = outE[:, :sidx+1].mean(1)
        np.save(out, outE[:, :sidx+1])
        print(f"sample {sidx+1}: E/N {cm.mean()/98:.6f}({cm.std(ddof=1)/np.sqrt(C)/98:.6f}) acc {np.mean(accs):.3f} {time.time()-t0:.0f}s", flush=True)
cm = outE.mean(1)
print("FINAL E/N %.6f(%.6f) acc %.3f %.0fs" % (cm.mean()/98, cm.std(ddof=1)/np.sqrt(C)/98, np.mean(accs), time.time()-t0), flush=True)
np.save(out, outE)
