import json, sys
from fractions import Fraction as F
import tvcert
d = json.load(open(sys.argv[1]))
bounds = {int(k): (F(v['lower']), F(v['upper'])) for k, v in d['sectors'].items()}
verdict, hullN, trans = tvcert.hull(bounds, 16)
print('V', d['V'], 'hull', hullN)
for N in sorted(bounds):
    v = verdict[N]
    extra = ''
    if v['status'] == 'excluded':
        extra = 'margin %.9f chord %s' % (float(v['margin']), v['chord'])
    if v['status'] == 'ground' and v.get('mu_lo') is not None and v.get('mu_hi') is not None:
        extra = 'mu window (%.9f, %.9f)' % (float(v['mu_lo']), float(v['mu_hi']))
    print(N, '[%.9f, %.9f]' % (float(bounds[N][0]), float(bounds[N][1])), v['status'], extra)
for t in trans:
    print('transition', t['frm'], '->', t['to'], '[%.12f, %.12f]' % (float(t['mu_lo']), float(t['mu_hi'])))
json.dump(dict(hull=hullN, verdict={str(k): {kk: (tvcert.fs(vv) if isinstance(vv, F) else vv) for kk, vv in v.items()} for k, v in verdict.items()}, transitions=[dict(frm=t['frm'], to=t['to'], mu_lo=tvcert.fs(t['mu_lo']), mu_hi=tvcert.fs(t['mu_hi'])) for t in trans]), open(sys.argv[2], 'w'), indent=1)
