import numpy as np, obcs2, pair, cells, sys
L, M, b, J = cells.cell("sqo-12x12-0.3"); N = L*M
for dxy in (0., .2):
  for stag in (0., .3, .6, 1.0, 1.5):
    for d in (0.5, 1.0):
        f, off = obcs2.fbcs(L, M, False, d=d, dxy=dxy, stag=stag)
        c = pair.Cell(N, b, J, f); x = c.start(16, 1); x, o, a, xs = c.run(x, pair.HOST, 3, 60, 60, 2, 0, mode=0)
        m, se = pair.mean_se(o[...,0]); print(f"d {d} dxy {dxy} stag {stag}: E/N {m/N:.6f}({se/N:.6f}) var/N {o[...,0].var()/N:.4f} acc {a.mean():.3f}", flush=True)
