"""Read the already saved predictions, then join the public values and earlier trials."""
import csv
import json
from pathlib import Path

from transfer import jobs

first = Path('../frozen-four')


def table(path, key):
    with open(path) as f:
        return {x[key]: x for x in csv.DictReader(f)}


def load(path):
    with open(path) as f:
        data = list(map(json.loads, f))
    out = {x['instance']: x for x in data}
    assert len(data) == len(out) == 44
    return out


def score():
    t = table(first / 'targets.csv', 'instance_id')
    prev = table(first / 'comparison.csv', 'instance')
    p = load('predictions.jsonl')
    rows = []
    for n, r, b in jobs():
        key = f'Hchain/chain_{n}_O_R{r:g}_{b}'
        x = p[key]
        row = dict(instance=key, donor=x['donor'], aligned=x['aligned'],
                   direct=x['direct'], det=x['det'], vs_det=x['det']-x['aligned'],
                   vs_direct=x['direct']-x['aligned'])
        if n in (30, 50):
            ref = t[key]
            assert ref['method'] == 'HF' and ref['verifier'] == 'False'
            listed = float(ref['target'])
            limit = max(1.e-7, 2*float(ref['sigma'] or 0.))
            previous = prev[key]
            assert listed == float(previous['listed'])
            covered = previous['prior'] or ('previous pass' if int(previous['clears']) else '')
            gap = listed-x['aligned']
            row.update(listed=listed, gap=gap, vs_pair=float(previous['estimate'])-x['aligned'],
                       clears=int(gap > limit), prior=covered, fresh=int(not covered and gap > limit),
                       direct_clears=int(listed-x['direct'] > limit))
        rows.append(row)
    with open('comparison.csv', 'w') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    for field in ('gap', 'vs_det', 'vs_pair', 'vs_direct', 'fresh', 'direct_clears'):
        a = [x[field] for x in rows if field in x]
        print(field, sum(v>1.e-7 for v in a), len(a), min(a), max(a))
    return rows


if __name__ == '__main__':
    score()
