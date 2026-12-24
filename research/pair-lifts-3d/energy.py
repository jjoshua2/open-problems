"""Energy of a stored state on fresh samples.  python energy.py state.npz electrons rs tau seed draws"""
import json, sys, numpy as np, fn3
from vmc3 import mean_se, rhat
path, N, rs, tau, seed, draws = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]); g = fn3.Gas(N, rs); P, x = fn3.load(path, "x"); xs, a = g.sample(P, x, seed, 40, draws, 16, tau); o = g.ev(P, xs); e = o["E"]
out = dict(seed=seed, samples=int(e.size), energy=mean_se(e), sd=float(e.std()), rhat=[rhat(e), rhat(o["val"])], acceptance=float(a[0])); print(json.dumps(out)); json.dump(out, open(f"{path[:-4]}_energy{seed}.json", "w"), indent=1)
