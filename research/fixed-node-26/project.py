"""Fixed-node energies: python project.py <nodes> <tau> <walkers> <steps> <seed>"""
import sys, time, os, numpy as np, fn
BANKS = os.environ.get("BANKS", "/home/user/banks")
def nodes(name):
    s = fn.load("nodes/params-26_30.npz")
    if name == "plane": return s.copy(kind=0)
    if name == "patunz": return s.copy(c=np.zeros(64))
    if name == "moved": return s
    z = np.load(name); return fn.State(30, z["base"], z["field"], z["c"], int(z["kind"]))
if __name__ == "__main__":
    name, tau, nw, steps, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    s = nodes(name); X = np.load(BANKS + "/base17x.npy"); X = X[:, 100:].reshape(-1, 52)
    x = X[np.random.default_rng(seed).choice(len(X), nw, replace=False)]; t = time.time()
    if name != "moved": x = s.vmc(x, seed, 400, 1, 1, .13)[0][:, 0]
    v = s.vmc(x[:256], seed + 1, 200, 40, 40, .13)[1][:, :, 4]
    x, st = fn.dmc(s, x, seed + 2, tau, -31955., int(2500 / tau), steps)
    m, e = fn.block(st[:, 0]); h = len(st) // 2
    tag = os.path.basename(name).replace(".npz", "")
    np.savez(fBANKS + "/dmc_{tag}_{tau:g}_{nw}_{seed}.npz", st=st, vmc=v)
    print(f"{tag:10s} tau {tau:4g} nw {nw} VMC %.2f+-%.2f  FN %.2f+-%.2f  halves %.2f %.2f acc %.4f ess %.2f  time %.0f" % (*fn.mean_se(v), m, e, st[:h, 0].mean(), st[h:, 0].mean(), st[:, 2].mean(), st[:, 3].mean(), time.time() - t), flush=True)
