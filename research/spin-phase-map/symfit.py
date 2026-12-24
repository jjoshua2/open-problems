"""Pair states with the full symmetry of the hexagon pattern.
python3 symfit.py box R rate steps samples seconds seed out [start.npz]     R: longest pair kept (cubic cells); without a start file, weak bonds get random signs (PLUS=1: all positive, plus noise).
SYM=cubic keeps only the 16-site repeat."""
import os, sys, time, numpy as np, wide, pair, opt, pattern_symmetry as ps, signsearch
from signs_all import dimers, setup
if __name__ == "__main__":
    box, R, rate, steps, S, maxt, seed, out = sys.argv[1], *map(float, sys.argv[2:4]), *map(int, sys.argv[4:6]), float(sys.argv[6]), int(sys.argv[7]), sys.argv[8]; B, ch, cls, st, wk = setup(box); r = np.random.default_rng(seed)
    if os.environ.get("SYM") == "cubic": cls = signsearch.cubic(B)   # only the repeat of the cubic cell
    cls, K = wide.cut(B, cls, R)
    if len(sys.argv) > 9: z = np.load(sys.argv[9]); v = wide.bin_(cls, z["f"].astype(float), K); x = z["x"]
    else:
        v = .02 * r.standard_normal(K); v[-1] = 0; S0 = ps.strong(B, ch); bonds = np.unique([cls[b] for b in map(tuple, B.b)]); v[bonds] = .15 + .1 * r.standard_normal(len(bonds)) if os.environ.get("PLUS") else r.choice([-1, 1], len(bonds)) * r.uniform(.2, .5, len(bonds)); v[np.unique([cls[tuple(s)] for s in S0])] = 1; x = dimers(B, ch, 16, r)
    c = pair.Cell(B.N, B.b, 1., v[cls]); t0 = time.time(); v, x, h = opt.optimise(c, cls, v, steps, S, rate=rate, seed=seed, log=0, x=x, burn=40, maxt=maxt); n = max(1, len(h) // 4); np.savez_compressed(out, f=v[cls].astype(np.float32), x=x, hist=h, box=box)
    print(box, "R", R, K - 1, "numbers, seed", seed, "start %.4f" % h[0], "quarters", " ".join("%.5f" % np.mean(q) for q in np.array_split(h, 4)), len(h), "steps", f"{time.time() - t0:.0f} s", flush=True)
