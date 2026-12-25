"""Energy with the factor, from random spin arrangements instead of the saved walkers.
python3 wide_fresh.py state.npz t burn samples seed [out.json]"""
import sys, json, time, numpy as np, wide, pair
p, t, W, T, seed = sys.argv[1], float(sys.argv[2]), *map(int, sys.argv[3:6]); z = np.load(p); B = wide.Box(str(z["box"])); N = B.N; c = pair.Cell(N, B.b, 1., z["f"].astype(float)); t0 = time.time()
x, o, _, _ = c.run(c.start(32, seed), pair.HOST, seed, W, 60, 2, 0, mode=0); m, s = pair.mean_se(o[..., 0]); q = 1.5 * float(np.median(o[..., 1]))
x, o, a, _ = c.run(x, pair.factor(t, m, q), seed + 1, 100, T, 2); e, se = pair.mean_se(o[..., 3]); quarters = [round(float(k.mean() / N), 6) for k in np.array_split(o[..., 3], 4, axis=1)]
r = dict(state=p, box=str(z["box"]), sites=N, t=t, m=float(m), q=q, host=m / N, host_se=s / N, direct=e / N, direct_se=se / N, quarters=quarters, samples=int(o[..., 3].size), acc=float(np.mean(a)), seed=seed, start="random")
print(json.dumps(r), f"{time.time() - t0:.0f} s", flush=True)
if len(sys.argv) > 6: json.dump(r, open(sys.argv[6], "w"), indent=1)
