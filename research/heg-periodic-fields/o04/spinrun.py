from grads import *
from spinmodes import *
import sys
res_fn = Path('o04/data/spinmodes.json')
res = json.loads(res_fn.read_text()) if res_fn.exists() else {}
for key in sys.argv[1:]:
    if key in res: continue
    y, G, n, r = gradients(key)
    o = analyse(y, n, r, grad=G.reshape(-1, n, 2))
    o['E'] = [float(v) for v in desc(y)['E']]
    res[key] = o
    res_fn.write_text(json.dumps(res, indent=1))
    print(key, 'E', np.round(o['E'], 2), flush=True)
    for a, row in o['rows'].items():
        print('  mode', o['modes'][int(a)], 'q', round(o['q'][int(a)], 3), 'qrs', round(o['qrs'][int(a)], 2),
              'dE/dlam', np.round(row['dEdlam'], 2), 'curv', np.round(row['curvature'], 2), flush=True)
