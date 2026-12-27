import sys, numpy as np, pair, cells
z = np.load(sys.argv[1]); name = sys.argv[2]
L, M, b, J = cells.cell(name); N = L*M
c = pair.Cell(N, b, J, z["f"]); x = c.start(16, 3)
x, o, a, xs = c.run(x, pair.HOST, 5, 60, 20, 2, 0, mode=0)
print(name, "host E/N %.6f(%.6f)" % tuple(q / N for q in pair.mean_se(o[..., 0])), "acc %.3f" % a.mean())
