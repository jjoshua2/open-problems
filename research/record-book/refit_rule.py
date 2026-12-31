"""How much does a trained state of the 2D gas leave?

States refitted at their own size by the recipe of N-07 (pair, shell, layer, backflow and a bounded three-electron term) stop at about the same share of the
correlation energy above the fixed-node level, whatever the size or density, and a somewhat smaller one with all spins alike. The run prints the share of every
refitted state, leaves each one out in turn, and writes a forecast for every cell without a refit (refit_forecasts.csv). The own-energy factor, which adds the state's local energy, is shown for comparison.

    python3 refit_rule.py"""
import csv

import numpy as np

from gas2d import targets
from heg_table import bulk

# uHa per electron, own direct samples, from the logs of the hub (branch research-index)
REFITTED = {
    'square_114_P_57_57_5': (-149453.6, 10., 'N-07'), 'square_42_P_21_21_10': (-85609.2, 2.5, 'X-refit-42b10-limit'), 'square_74_P_37_37_10': (-85434.1, 7.5, 'X-refit-74b10'),
    'square_114_P_57_57_20': (-46247.3, 4.7, 'X-refit-114b20'), 'square_74_P_37_37_30': (-31907.5, .2, 'X-package-74-crowding'), 'square_114_P_57_57_30': (-31893.6, .4, 'X-package-114-crowding'),
    'square_37_P_37_0_5': (-144661., 9., 'X-refit-37p5'), 'square_57_P_57_0_5': (-143668.5, 4.5, 'X-refit-57p5'),
    'square_37_P_37_0_10': (-84896.3, 1.1, 'X-refit-37p10'), 'square_57_P_57_0_10': (-84598.5, 2.1, 'X-refit-57p10')}
# not used for the rule: read only after the forecast was written
TEST = {'square_113_P_113_0_10': (-84579.3, 1.8, 'X-refit-113p10'), 'square_113_P_113_0_5': (-143693.9, 5.8, 'X-refit-113p5'),
        'square_69_P_69_0_30': (-31941.16, .53, 'X-refit-69p30')}
# forecast with the split by spin, from the 13 states above, before these results were read: (energy, error, log, forecast, its error)
LATER = {'square_74_P_37_37_5': (-149824.5, 7.9, 'X-refit-74b5', -149813, 85), 'square_74_P_37_37_20': (-46295.5, .7, 'X-refit-74b20', -46279, 11),
         'square_57_P_57_0_40': (-24426.2, .2, 'X-refit-57p40', -24428, 5), 'square_69_P_69_0_40': (-24432.5, .2, 'X-refit-69p40', -24440, 5),
         'square_57_P_57_0_30': (-31908.4, 2.3, 'X-refit-57p30-muse', -31918, 6)}
FACTOR = {'square_26_P_13_13_30': (-31982.3, .7, 'X-own-energy-cells'), 'square_21_P_21_0_30': (-32057.8, .5, 'X-own-energy-cells')}


def correlation(name):
    a = name.split('_')
    return 1e6 * abs(float(bulk(2, float(a[-1]), (int(a[-3]) - int(a[-2])) / int(a[1]))[2]))


if __name__ == '__main__':
    level = {i[6:]: (1e6 * t, 1e6 * s) for i, (t, s, _) in targets(beyond=False).items()}
    share = lambda i, e: 100 * (e - level[i][0]) / correlation(i)
    for title, states in (('Refitted states', REFITTED), ('Not used for the rule', TEST), ('With the own-energy factor', FACTOR)):
        print(title)
        for i, (e, s, log) in states.items():
            print('  %-24s %4.0f above the fixed-node level %.0f(%.0f): %.2f%% of the correlation energy  [%s]' % (i, e - level[i][0], *level[i], share(i, e), log))
    v = {i: share(i, e) for i, (e, *_) in REFITTED.items()}
    mean, spread = np.mean(list(v.values())), np.std(list(v.values()), ddof=1)
    print('Share left by a refit: %.2f%%, spread %.2f%%' % (mean, spread))
    for i, (e, *_) in REFITTED.items():
        f = level[i][0] + np.mean([v[j] for j in v if j != i]) / 100 * correlation(i)
        print('  left out %-24s forecast %.0f, found %.0f, miss %+.0f' % (i, f, e, e - f))
    for i, (e, *_) in TEST.items():
        f = level[i][0] + mean / 100 * correlation(i)
        print('  test     %-24s forecast %.0f, found %.0f, miss %+.0f' % (i, f, e, e - f))
    for i, (e, s, _, f, err) in LATER.items():
        print('  later    %-24s forecast %.0f(%.0f), found %.1f(%.1f), miss %+.1f errors' % (i, f, err, e, s, (e - f) / np.hypot(s, err)))
    # with the test states in hand: states with all spins alike leave less, so the forecasts use the mean of the same spin
    done = {**REFITTED, **TEST, **LATER}
    alike = lambda i: i.split('_')[-2] == '0'
    rest = {}
    for kind, title in ((False, 'balanced'), (True, 'all spins alike')):
        v = [share(i, e) for i, (e, *_) in done.items() if alike(i) == kind]
        rest[kind] = np.mean(v), np.std(v, ddof=1)
        print('Share left, %s: %.2f%%, spread %.2f%%, %d states' % (title, *rest[kind], len(v)))
    state = {r['instance_id'][6:]: r for r in csv.DictReader(open('data/progress.csv')) if r['instance_id'].startswith('HEG2D')}
    with open('refit_forecasts.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('instance_id best_now after_refit error expected_gain'.split())
        for i, (t, s) in sorted(level.items(), key=lambda x: (float(x[0].split('_')[-1]), x[0])):
            if i in done or i not in state or float(i.split('_')[-1]) < 5:
                continue
            mean, spread = rest[alike(i)]
            e, err = t + mean / 100 * correlation(i), np.hypot(s, spread / 100 * correlation(i))
            best = min(1e6 * float(x) for x in (state[i]['listed_energy'], state[i]['our_energy']) if x)
            w.writerow(['HEG2D/' + i, '%.1f' % best, '%.0f' % e, '%.0f' % err, '%.0f' % (best - e)])
            print('  forecast %-24s %.0f(%.0f), best state now %.0f, gain %.0f' % (i, e, err, best, best - e))
