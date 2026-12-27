import sys, time, json, numpy as np, pair, cell576
bc = sys.argv[1]; seed = int(sys.argv[2]); ts = [float(v) for v in sys.argv[3].split(',')]
burn = int(sys.argv[4]); count = int(sys.argv[5]); src = sys.argv[6]
sc = json.load(open(f"scan_{bc}_s11.json"))
c = cell576.load(bc); N = c.N
x = np.load(src)
def hills(ee):
    med = np.median(ee); d = np.sort(np.abs(ee - med))[::-1]
    kk = max(5, int(0.02 * len(d)))
    h2 = 1 / np.mean(np.log(d[:kk] / d[kk])) if d[kk] > 0 else np.nan
    ks = max(5, int(np.sqrt(len(d))))
    hs = 1 / np.mean(np.log(d[:ks] / d[ks])) if d[ks] > 0 else np.nan
    return h2, hs
for t in ts:
    tw = np.array([t, sc["m"], sc["q"], 0.0])
    t0 = time.time()
    y, o, a, xs = c.run(x.copy(), tw, seed, burn, count, 2, 1, mode=1)
    e = o[..., 3] / N
    m, s = pair.mean_se(e)
    h2, hs = hills(e.ravel())
    listed = -0.428720
    print(f"bc{bc} seed{seed} lan t={t} E/N {m:.6f} ({s:.6f}) acc {a.mean():.3f} hill2 {h2:.2f} hillsqrt {hs:.2f} n {e.size} SE_below {(listed-m)/s:.1f} {time.time()-t0:.1f}s", flush=True)
    print("  chain", np.round(e.mean(1), 6), flush=True)
    np.savez(f"lan_{bc}_t{t}_seed{seed}_n{e.size}.npz", e=e, x=y, xs=xs, tw=tw)
