"""Rows that may be copies: two different problems whose energies per particle, from one paper and one method, agree to every digit
shown. The 102-atom hydrogen value at 1.4 bohr is one: it is the 70-atom value scaled to 102 atoms. Most other pairs come from
values printed with four digits, so each hit needs a look."""
import collections
import json

QMBL = 'data/qmbl.json'


def last_digit(x):
    """Size of the last digit shown."""
    text = '%r' % x
    return 10.0**-len(text.split('.')[1]) if '.' in text and 'e' not in text else 1.0


def pairs(minimum_digits=6):
    groups = collections.defaultdict(list)
    for x in json.load(open(QMBL))['instances']:
        n = x.get('per_site_divisor') or 1
        for r in x['rows']:
            if r['energy'] and abs(r['energy']) / last_digit(r['energy']) >= 10**(minimum_digits - 1):
                groups[x['model'], str(r.get('reference')), r['method'], str(r.get('ansatz'))].append((r['energy'] / n, last_digit(r['energy']) / n, x['instance_id'], r['energy']))
    for (model, reference, method, ansatz), rows in groups.items():
        rows.sort()
        for a, b in zip(rows, rows[1:]):
            if a[2] != b[2] and b[0] - a[0] <= 0.51 * max(a[1], b[1]):
                yield a[2], b[2], a[3], b[3], method, reference[:40]


if __name__ == '__main__':
    for hit in pairs():
        print('%-46s %-46s %.9g  %.9g  %s | %s' % hit)
