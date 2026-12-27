import sys, numpy as np, pair, cells, second
z = np.load(sys.argv[1]); name = str(z["name"]); L, M, b, J = cells.cell(name); N = L * M
c = pair.Cell(N, b, J, z["f"]); n, s, cc = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); C = 32
tw = np.array(z["tw"], float); tw[6] = cc; nr = second.near(c, -1); h = C // 2
x = np.concatenate([np.concatenate([z["x"]] * (h // len(z["x"]) + 1))[:h], c.start(h, s)])
x, *_ = c.run(x, pair.factor(.2, tw[1], tw[2]), 700 + s, 200, 1, 1, 0)
x, o, a, xs = second.run2(c, nr, x, tw, 900 + s, 40, n, 2, 1)
e = o[..., 4].ravel() / N
def hill(v, k):
    y = np.sort(np.abs(v - np.median(v)))[::-1]; return 1/np.mean(np.log(y[:k]/y[k]))
np.savez(sys.argv[5], e=e, X=xs.reshape(-1, N), o=o)
ch = o[..., 4] / N
print(name, "c", cc, "seed", s, "n", len(e), "E/N %.6f(%.6f)" % pair.mean_se(ch), "| stored %.6f random %.6f" % (ch[:h].mean(), ch[h:].mean()), "| hill(sqrt n) %.2f hill(1%%) %.2f" % (hill(e, int(np.sqrt(len(e)))), hill(e, len(e)//100)), "| sd %.5f q[.001,.999]" % e.std(), np.round(np.quantile(e, [.001, .999]), 4), "acc %.3f" % a.mean(), flush=True)
