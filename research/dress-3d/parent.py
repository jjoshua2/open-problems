"""Plain smooth parent: the published form (pairs, backflow, four shells), refitted.  python parent.py electrons rs iterations tau"""
import os, sys, numpy as np, fn3, opt3, vmc3
N, rs, its, tau = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), float(sys.argv[4]); g = fn3.Gas(N, float(rs)); W = os.environ.get("PATUNZ", "/home/user/patunz"); out = f"data/parent{N}_{rs}.npz"; more = os.path.exists(out); seed = int(os.environ.get("SEED", 100)); names = os.environ.get("TERMS", "u h p").split()
if more: z = np.load(out); P = {k: z[k] for k in fn3.KEYS}
else: P = vmc3.published(g.C, f"{W}/checkpoints/sc_{N}_P_{N//2}_{N//2}_{rs}.npz")
x = g.sample(P, g.start(256, seed), seed, 60, 1, 10, tau)[0][:, -1]; P, x, h = opt3.run(g, P, names, its, x, tau, seed, draws=int(os.environ.get("DRAWS", 64)), rate=float(os.environ.get("RATE", .7))); np.savez(out, x=x, hist=h, **P)
xs, a = g.sample(P, x, 7, 20, 100, 10, tau); o = g.ev(P, xs); e = o["E"]; print("fresh E %.2f +- %.2f" % vmc3.mean_se(e), "sd %.0f acc %.2f rhat %.4f %.4f" % (e.std(), a[0], vmc3.rhat(e), vmc3.rhat(o["val"])))
