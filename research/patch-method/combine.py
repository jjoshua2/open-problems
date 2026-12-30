"""Forecasts of RECIPE.md from patches.jsonl"""
import json

from patches import limit

best = {}
for line in open('patches.jsonl'):
    r = json.loads(line)
    r['energy'], r['error'] = limit(r['weights'], r['energies'])
    k = r['model'], r['g'], r['lx'], r['ly']
    if k not in best or r['multiplets'][0] > best[k]['multiplets'][0]:
        best[k] = r

for model, g in sorted({k[:2] for k in best}):
    E = lambda a, b: best[model, g, a, b]
    e = {}
    for L in (4, 6, 8, 10):
        if all((model, g, *s) in best for s in ((L, L), (L, L - 2), (L - 2, L - 2))):
            a, b, c = E(L, L), E(L, L - 2), E(L - 2, L - 2)
            e[L] = (a['energy'] - 2 * b['energy'] + c['energy']) / 4, (a['error'] ** 2 + 4 * b['error'] ** 2 + c['error'] ** 2) ** .5 / 4
    print(model, g, ' '.join('e(%d) = %.6f (DMRG %.6f)' % (L, *v) for L, v in e.items()))
    sizes = sorted(e)
    if len(sizes) < 2:
        continue
    s, L = sizes[-2:]
    if model == 'ss':
        out, err = e[L][0], abs(e[L][0] - e[s][0])
    else:
        x = [1 / (n - 1) ** 3 for n in (s, L)]
        out = (e[L][0] * x[0] - e[s][0] * x[1]) / (x[0] - x[1])
        err = abs(out - e[L][0]) / 2
    print('   forecast from L <= %d: %.6f +- %.6f' % (L, out, err + e[L][1]))
