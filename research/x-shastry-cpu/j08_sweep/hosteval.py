import sys, numpy as np, pair, cells
for fn in sys.argv[1:]:
    z = np.load(fn); name = str(z["name"]); L, M, b, J = cells.cell(name); N = L*M
    c = pair.Cell(N, b, J, z["f"]); x = c.start(32, 5)
    x, o, a, _ = c.run(x, pair.HOST, 7, 300, 100, 2, 0, mode=0)
    print(fn, name, "host E/N %.6f(%.6f)" % tuple(q / N for q in pair.mean_se(o[..., 0])), "var/N %.4f" % (o[..., 0].var()/N), flush=True)
