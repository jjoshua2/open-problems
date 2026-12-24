"""How the first published targets fared: every cell whose best energy has dropped since then, with the share of the gap to the target that was closed.

The first table is targets.csv of commit 30cf472 (23 December 2026). Later energies come from data/progress.csv after merge_progress.py. Writes scorecard.csv."""
import collections
import csv
import io
import subprocess

import numpy as np

FIRST = '30cf472'


def main():
    first = csv.DictReader(io.StringIO(subprocess.run(['git', 'show', FIRST + ':./targets.csv'], capture_output=True, text=True, check=True).stdout))
    best = {r['instance_id']: [float(r[k]) for k in ('listed_energy', 'our_energy') if r[k]] for r in csv.DictReader(open('data/progress.csv'))}
    rows = []
    for r in first:
        now = min(best.get(r['instance_id'], []), default=None)
        if now is None or not r['best_energy']:
            continue
        before, target = float(r['best_energy']), float(r['target'])
        if before > target and (before - now) / (before - target) > .01:
            rows.append((r['instance_id'], r['rule'], before, now, target, (before - now) / (before - target)))
    rows.sort(key=lambda r: (r[1], r[5]))
    with open('scorecard.csv', 'w') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['instance_id', 'rule', 'best_before', 'best_now', 'first_target', 'share_of_gap_closed'])
        w.writerows([*r[:2], *('%.9g' % x for x in r[2:5]), '%.2f' % r[5]] for r in rows)
    by = collections.defaultdict(list)
    for r in rows:
        by[r[1]].append(r[5])
    for rule, x in sorted(by.items(), key=lambda t: -len(t[1])):
        print('%-28s %3d cells improved, %2d passed the target; share of the gap closed: median %.2f, from %.2f to %.2f' % (rule, len(x), sum(v > 1 for v in x), np.median(x), min(x), max(x)))
    print('%d cells improved, %d passed the target' % (len(rows), sum(r[5] > 1 for r in rows)))


if __name__ == '__main__':
    main()
