"""sample.py STATE BATCHES [burn]: 64 chains, 8 samples a batch, one file a batch in $OUT/STATE; resumes from the last finished batch."""
import sys, os, time, numpy as np; from big import *
name, nb = sys.argv[1], int(sys.argv[2]); burn = int(sys.argv[3]) if len(sys.argv) > 3 else 300; out = os.path.join(os.environ.get("OUT", "/home/claude/n10/big"), name); os.makedirs(out, exist_ok=True)
lat, st, nup = load(name); g = geom(lat); nc = 64; x = H.random_conf(lat, nc, nup, nup, 21); r = H.seeds(nc, 22); b0 = 0; t0 = time.time()
while os.path.exists(f"{out}/{b0}.npz"): b0 += 1
if b0: d = np.load(f"{out}/{b0 - 1}.npz"); x, r = d["x"].copy(), d["r"].copy()
elif os.path.exists(f"{out}/burn.npz"): d = np.load(f"{out}/burn.npz"); x, r = d["x"].copy(), d["r"].copy()
else:
    for k in range(10): _, _, l, info = st.run(x, r, seeded=k > 0, burn=burn // 10, ns=1, single=True, eloc=False); print("burn", k, "log psi %.2f" % l.mean(), info, "%.0fs" % (time.time() - t0), flush=True)
    np.savez(f"{out}/burn.npz", x=x, r=r)
for b in range(b0, nb):
    oc, _, _, info = st.run(x, r, ns=8, thin=3, single=True, eloc=False); conf = oc.reshape(-1, lat.L).copy(); rt, ol = ratios(st, conf); e, O, Dv = dvec(lat, g, st.U, conf, rt)
    np.savez(f"{out}/tmp.npz", x=x, r=r, conf=conf, rt=rt, e=e, O=O, D=Dv); os.replace(f"{out}/tmp.npz", f"{out}/{b}.npz")
    if b % 5 == 0: print(b, "E/site %.5f" % (e.mean() / lat.L), info, "%.0fs" % (time.time() - t0), flush=True)
