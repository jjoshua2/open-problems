"""Line scan theta = a * theta_fit (held-out halves) to see energy/S2/ESS trade-off."""
import sys, json, numpy as np, rwanal as A
from opt import subset
name, path, js, key = sys.argv[1:5]
R = A.load(path, name); d = json.load(open(js)); th = np.array(d[key]['theta'])
ch = R['chains']; uc = np.unique(ch); mA = np.isin(ch, uc[::2])
print(name, key, 'nconf', len(R['E0']))
for a in [0, 0.25, 0.5, 0.75, 1.0, 1.25]:
    row = []
    for lab, Q in [('A', subset(R, mA)), ('B', subset(R, ~mA)), ('all', R)]:
        o = A.evaluate(Q, a * th)
        row.append(f'{lab}: dE {o["dE_uhae"]:+7.1f}+-{o["dE_err"]:5.1f} S2 {o["S2"]:+.2f}+-{o["S2_err"]:.2f} ESS {o["ess"]:.2f}')
    print(f'  a={a:.2f} ' + ' | '.join(row), flush=True)
