import sys, json, numpy as np, rwanal as A
name, path, js = sys.argv[1], sys.argv[2], sys.argv[3]
R = A.load(path, name); d = json.load(open(js)); n = R['n']
for k in ['Emin', 'S2min', 'Es2zero']:
    th = np.array(d[k]['theta']); dF = R['F'] @ th
    lw = 2 * (dF - dF.max()); w = np.exp(lw); w /= w.sum()
    E = R['E0']
    idx = np.argsort(-w)[:5]
    print(name, k, 'max w %.3f' % w.max(), 'top5 w', np.round(w[idx], 3), 'sum top5 %.3f' % w[idx].sum(), 'dF range %.2f' % (dF.max() - dF.min()),
          'E0 at top-weight cfgs (uHa/e):', np.round(E[idx] / n * 1e6, 0), 'E0 mean %.0f sd %.0f' % (E.mean() / n * 1e6, E.std() / n * 1e6))
    # energy change if the top-weight configs are dropped
