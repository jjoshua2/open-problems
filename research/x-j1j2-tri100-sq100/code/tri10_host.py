import sys, time, numpy as np, tri, pair
t0 = time.time()
for ax, ay in ((1, -1), (1, 1), (-1, 1), (-1, -1)):
    try:
        c, gap = tri.dirac(10, 10, 0.125, ax, ay); print("bc", ax, ay, "gap", gap, flush=True)
    except Exception as e:
        print("bc", ax, ay, "ERR", e, flush=True); continue
    c2, x = tri.warm(10, 10, 0.125, 32, 1, ax, ay)
    x, o, a, _ = c.run(x, pair.HOST, 5, 100, 100, 2, 0, mode=0)
    m, se = pair.mean_se(o[..., 0]); print("  host E/N %.6f(%.6f) var/N %.4f acc %.3f %.0fs" % (m / 100, se / 100, o[..., 0].var() / 100, a.mean(), time.time() - t0), flush=True)
    np.savez(f"/workspace/x_j1j2_100/runs/tri10_host_{ax}_{ay}.npz", name="tri-10x10-0.125", f=c.f, x=x, bc=[ax, ay])
