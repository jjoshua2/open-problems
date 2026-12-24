# SPDX-License-Identifier: Apache-2.0
"""O-23 paired deltas: two-direction minus one-scalar residual, per cell and inverse-variance pooled; sign tests."""
import json
import numpy as np
from pathlib import Path
W = Path('/workspace/o23_shell_response')
S = json.loads((W/'score.json').read_text())
C = S['cells']; P = json.loads((W/'frozen.json').read_text())['predictions']
L = ['map', 'amplitude', 'interaction', 'both']
groups = {'train': [n for n in C if C[n]['group']=='train'], 'retro': [n for n in C if C[n]['group']=='retro'],
          'fresh': [n for n in C if C[n]['group']=='fresh']}
groups['fresh_screened'] = [n for n in groups['fresh'] if n not in S['aggregate']['flagged_fresh']]
out = {}
for g, names in groups.items():
    for tag in ['along', 'null']:
        for lab in L:
            rows = []
            for n in names:
                d = C[n][f'{tag}.{lab}']
                rows.append((n, d['one'], d['two'], d['obs_se']))
            w = np.array([1/r[3]**2 for r in rows])
            one = np.array([r[1] for r in rows]); two = np.array([r[2] for r in rows])
            pone = (w*one).sum()/w.sum(); ptwo = (w*two).sum()/w.sum(); pse = np.sqrt(1/w.sum())
            # pooled absolute residuals (not a linear statistic; report RMS instead)
            out[f'{g}.{tag}.{lab}'] = dict(pooled_resid_one=float(pone), pooled_resid_two=float(ptwo), pooled_se=float(pse),
                rms_one=float(np.sqrt(np.mean(one**2))), rms_two=float(np.sqrt(np.mean(two**2))),
                mean_abs_one=float(np.mean(abs(one))), mean_abs_two=float(np.mean(abs(two))),
                cells_improved=int(np.sum(abs(two) < abs(one))), n=len(rows))
            print('%-15s %-5s %-11s pooled resid one %6.2f two %6.2f (+-%.2f) | RMS one %5.2f two %5.2f | mean|.| one %5.2f two %5.2f | improved %d/%d' % (
                g, tag, lab, pone, ptwo, pse, np.sqrt(np.mean(one**2)), np.sqrt(np.mean(two**2)), np.mean(abs(one)), np.mean(abs(two)), np.sum(abs(two)<abs(one)), len(rows)))
# sign tests for the perpendicular M residual and for net G
for g in ['retro', 'fresh', 'fresh_screened']:
    for tag, lab in [('null','map'), ('null','both'), ('along','both')]:
        agree = res = 0; det = []
        for n in groups[g]:
            d = C[n][f'{tag}.{lab}']
            pred = P[n][tag]['second'][L.index(lab)]
            r = abs(d['obs']) > d['obs_se']
            a = np.sign(pred) == np.sign(d['obs'])
            res += r; agree += (r and a)
            det.append('%s pred %+.2f obs %+.2f+-%.2f%s%s' % (n, pred, d['obs'], d['obs_se'], ' resolved' if r else '', ' agree' if a else ' DISAGREE'))
        print('sign', g, tag, lab, 'resolved', res, 'agree among resolved', agree)
        for x in det: print('    ', x)
        out[f'sign.{g}.{tag}.{lab}'] = dict(resolved=int(res), agree=int(agree), detail=det)
json.dump(out, open(W/'paired.json', 'w'), indent=1)
