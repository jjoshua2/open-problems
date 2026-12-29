"""Validate stored comparisons and gate provenance. No third-party dependencies."""
import csv
import json
from pathlib import Path

D = Path(__file__).resolve().parent


def table(path):
    with (D / path).open() as f:
        return list(csv.DictReader(f))


def read(path):
    return json.loads((D / path).read_text())


def verify():
    for num, filed in [(82, -112.90428524413696), (84, -112.87177033766945),
                       (119, -224.33607130630054)]:
        combined = read(f'cards/{num}-combine.json')
        assert combined['verified'] and not combined['second_sampler'] and not combined['problems']
        for seed, ref in zip((7291, 7292), combined['measurements'], strict=True):
            card = read(f'cards/{num}-{seed}.json')
            assert ref['seed'] == card['seed'] == seed
            assert ref['state_hash'] == card['state_hash'] == combined['measurements'][0]['state_hash']
            assert card['qualified'] and card['status'] == 'pass'
            assert abs(card['energy_total'] - filed) < 1e-12
            assert card['energy_total'] == combined['energy_total']
            assert card['sampling']['n_samples'] == 512 and abs(card['sampling']['z']) <= 4
    cuts = read('cuts.json')
    costs = {r['trial']: r for r in table('operator_cost.csv')}
    trials = table('trials.csv')
    assert set(costs) == set(cuts) and len(costs) == len(trials) == 27
    by_hash = {}
    for r in trials:
        suffix = r['instance'].split('_')[-1]
        key = ('' if 'SOC' in r['instance'] else 'tb-') + suffix + '-{chi}-{sweeps}-{kind}'.format(**r)
        c = costs[key]
        assert r['sha256'] == c['sha256']
        by_hash[r['sha256']] = r
        assert abs(float(r['sector'])) < 1e-8 and abs(float(r['imag'])) < 1e-10
        assert abs(float(r['energy']) - float(r['target']) - float(r['gap'])) < 1e-12
        assert int(c['grouped_width']) <= 26 and c['original_width'] == r['mpo_width']
        for version in ('original', 'grouped'):
            assert abs(float(c[version + '_energy']) - float(r['energy'])) < 1e-10
        profile = cuts[key]
        assert sorted(profile['site_order']) == list(range(len(profile['cuts']) + 1))
        for rank in ('32', '64'):
            assert max(t['tail'+rank] for t in profile['cuts']) == float(r['tail' + rank + '_max'])
    cards = list((D / 'checks').glob('gate-*.json'))
    assert len(cards) == 9
    for path in cards:
        item = read(path)
        trial = by_hash[item['state_hash']]
        assert item['status'] == 'pass' and item['qualified']
        assert abs(item['energy_total'] - float(trial['energy'])) < 1e-10
    for name in ('large.csv', 'connections.csv'):
        items = table(name)
        assert len(items) == 8 and max(float(x['max_abs_error']) for x in items) < 1e-10
    for nb in (9, 19):
        for chi in (64, 192):
            gaps = {r['kind']: float(r['gap']) for r in trials if int(r['chi']) == chi
                    and r['instance'] == f'Impurity/TB-DMFT-SOC_{nb}'}
            assert 0 < min(gaps['arms'], gaps['wings']) < gaps['real']
            print(nb, chi, 'gap ratio', gaps['real'] / min(gaps['arms'], gaps['wings']))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    verify()
