"""Draw unweighted samples of the mixed distribution (projected state times trial state): python mixed.py seed rounds"""
import os, sys, time, numpy as np, fn
B = os.environ.get("BANKS", "/home/user/banks"); seed, rounds = int(sys.argv[1]), int(sys.argv[2])
s = fn.load("nodes/params-26_30.npz"); X = np.load(B + "/base17x.npy")[:, 100:].reshape(-1, 52)
x = X[np.random.default_rng(seed).choice(len(X), 512, replace=False)]; x, _ = fn.dmc(s, x, seed, 15., -31995., 0, 170)
out, e, t = [], [], time.time()
for r in range(rounds): x, st = fn.dmc(s, x, seed + 1 + r, 15., -31995., 0, 12); out.append(x.copy()); e.append(st[:, 0].mean())
np.save(f"{B}/mixed_{seed}.npy", np.array(out)); print("mixed energy", fn.block(np.array(e), 10), "time", time.time() - t)
