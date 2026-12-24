"""Energies of a refitted dressed state on fresh samples: python compare.py dressed.npz electrons rs tau seed draws"""
import json, sys, numpy as np, fn3
from vmc3 import mean_se, rhat, jack
path, N, rs, tau, seed, draws = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]); g = fn3.Gas(N, rs); z = np.load(path); P = {k: z[k] for k in fn3.KEYS}; ref = {k: z["ref_" + k] for k in fn3.KEYS}; D, T = z["D"], float(z["T"])
xs, a = g.sample(P, z["x"], seed, 40, draws, 16, tau, T=T, D=D, ref=ref); o = g.ev(P, xs); A, G = g.factor(ref, D, xs, 4, seed=seed)[:2]; h = o["E"] + T * T * g.K * G; r = g.ev(ref, xs); w = 2 * (r["val"] - o["val"]); u = w + 2 * T * A; w, u = np.exp(w - w.mean()), np.exp(u - u.mean())
pair = lambda w, e: jack(lambda i: h[i].mean() - (w[i] * e[i]).sum() / w[i].sum(), len(h)); out = dict(seed=seed, samples=int(h.size), energy=mean_se(h), sd=float(h.std()), rhat=[rhat(h), rhat(o["val"])], acceptance=a.tolist(), minus_parent=pair(u, r["E"]), minus_parent_dressed=pair(w, r["E"] + T * T * g.K * G)); print(json.dumps(out)); json.dump(out, open(f"{path[:-4]}_energy{seed}.json", "w"), indent=1)
