"""Energy of a fit carried to any cell, no training there: jmeasure.py run.npz lx,ly,nup out.npz seed chains per [avg share] [burn]   resumable, saves every 8 samples a chain"""
import sys, os, time, numpy as np, hubbf as H, pbf, joint as J
f, cell, out, seed, nc, per = sys.argv[1], tuple(map(int, sys.argv[2].split(","))), sys.argv[3], *map(int, sys.argv[4:7]); avg = float(sys.argv[7]) if len(sys.argv) > 7 else 0.25; burn = int(sys.argv[8]) if len(sys.argv) > 8 else 150
ref = J.Ref(); c = J.Cell(ref, *cell); st = J.build(c, f, avg); L = c.L
def rhat(a): n = a.shape[1] // 2; h = np.concatenate([a[:, :n], a[:, n:2 * n]]); w = h.var(1, ddof=1).mean(); return np.sqrt((n - 1) / n + h.mean(1).var(ddof=1) / w)
if os.path.exists(out): d = np.load(out); x, r, E, lp = d["x"], d["r"], d["E"], d["lp"]
else: x = H.random_conf(c.g.lat, nc, c.nup, c.nup, seed); r = H.seeds(nc, seed); st.run(x, r, seeded=False, burn=burn, single=True, eloc=False); E = lp = np.empty((nc, 0))
while E.shape[1] < per:
    t = time.time(); _, oe, ol, i = st.run(x, r, ns=8, thin=2, single=True); E = np.concatenate([E, oe.T], 1); lp = np.concatenate([lp, ol.T], 1); np.savez(out + ".tmp.npz", x=x, r=r, E=E, lp=lp, cell=cell); os.replace(out + ".tmp.npz", out); m = E.mean(1)
    print(f"{out} {E.size} E/site {E.mean() / L:.6f} +- {m.std(ddof=1) / np.sqrt(nc) / L:.6f} var {E.var() / L:.4f} median-clipped {np.clip(E, np.median(E) - 8 * L ** .5 * .2, np.median(E) + 8 * L ** .5 * .2).mean() / L:.6f} R-hat {rhat(E):.4f} logpsi {rhat(lp):.4f} drift {i[1]:.0e} bad {i[2]:.0f} {oe.size / (time.time() - t):.0f}/s", flush=True)
