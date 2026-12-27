"""python hostmeas.py cell host.npz seed  -> host energy by direct sampling of the host"""
import sys, numpy as np, pair, cells
name, fn, s = sys.argv[1], sys.argv[2], int(sys.argv[3]); L, M, b, J = cells.cell(name); N = L*M
z = np.load(fn); c = pair.Cell(N, b, J, z["f"]); x = c.start(32, s)
x, o, a, _ = c.run(x, pair.HOST, 50 + s, 150, 150, 2, 0, mode=0)
print(name, fn, "seed", s, "host E/N %.6f(%.6f)" % tuple(q / N for q in pair.mean_se(o[..., 0])), "var/N %.4f acc %.3f" % (o[..., 0].var()/N, a.mean()), flush=True)
