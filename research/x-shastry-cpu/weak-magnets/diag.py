import sys, numpy as np, pair, cells, second
z = np.load(sys.argv[1]); name = str(z['name']); L, M, b, J = cells.cell(name); N = L*M; c = pair.Cell(N, b, J, z['f']); nr = second.near(c, -1); tw = np.array(z['tw'], float); tw[6] = 0
x = np.concatenate([z['x']] * 2)[:32]; x, o, a, xs = second.run2(c, nr, x, tw, 5, 40, 60, 2, 1); e = o[..., 4] / N
print(name, 'tw', np.round(tw, 4)); print('quantiles', np.round(np.quantile(e, [0, .001, .01, .5, .99, .999, 1]), 5)); print('mean', e.mean(), 'median', np.median(e))
X = xs.reshape(-1, N); T = second.table2(c, nr, X)[:, -1]; lp = T[:, 0]
idx = np.argsort(e)[:5]; print('lowest E', e.ravel()[idx], 'their host E_L', T[idx, 0], 'R', T[idx, 1], 'W', T[idx, 2])
