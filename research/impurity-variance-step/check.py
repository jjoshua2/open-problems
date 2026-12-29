"""Offline audit of the archived evidence. Run without -O. No solver required."""
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
TARGET = -219.76691098485568
TOL = 1e-10
assert __debug__


def read(f):
    return json.loads((ROOT / f).read_text())


def near(a, b):
    assert abs(a-b) < TOL, (a, b)


def pairs():
    old = read('../impurity-optimizer/checks/large19/first.json')
    steps = {256: (old['state_hash'], old['energy_total'])}
    for path in sorted((ROOT / 'solver').glob('step*.json')):
        x = read(path)
        assert x['cap'] == x['actual']
        near(x['energy'] - TARGET, x['gap'])
        steps[x['cap']] = x['sha256'], x['energy']
    for cap in (320, 384, 512, 640, 768, 960):
        x = read(next((ROOT / 'solver').glob(f'step*-chi{cap}.json')))
        h, e = steps[640 if cap == 960 else 256]
        assert x['parent'] == h and x['start'] == e
    last = float('inf')
    for cap in (256, 384, 512, 768, 960):
        c = read(f'solver/center{cap}.json')
        assert c['state_hash'] == steps[cap][0]
        near(c['energy_total'], steps[cap][1])
        assert 0 < c['variance_total'] < last
        last = c['variance_total']
        if cap == 256:
            near(c['variance_total'], old['variance_total'])
        if cap >= 768:
            y = read(f'solver/cross{cap}.json')
            assert y['sha256'] == c['state_hash']
            for k in ('real', 'complex_expectation', 'file_energy'):
                near(y[k], steps[cap][1])
            near(y['imaginary'], 0)
    r = read('solver/res64.json')
    for i in (64, 128):
        a = read(f'solver/res{i}.json')
        assert a['parent'] == old['state_hash'] and a['exact_variance'] == old['variance_total']
        near(a['expected_change'], a['contracted'] - old['energy_total'])
        near(a['captured'], a['coupling']**2 / ((1-a['overlap']**2)*a['exact_variance']))
        assert steps[256+i][1] < a['contracted'] < old['energy_total']
    h = read('solver/recycle.json')
    assert h['inputs'][:2] == [r['parent'], r['trial']]
    near(h['line'], r['contracted'])
    near(h['history'], h['raw_tenpy'])
    assert h['history'] < h['line'] - TOL
    near(h['compressed'], r['contracted'])
    for label, (sha, energy) in [('res64', (r['trial'], r['contracted'])),
                                  ('soc768', steps[768]), ('soc960', steps[960])]:
        def card(which):
            return read(f'checks/{label}/{which}.json')
        entry, plan, summary = map(card, ('entry', 'plan', 'summary'))
        assert entry['target']['energy_per_site'] == TARGET
        assert entry['new_record'] == (energy < TARGET)
        assert entry['verified'] and entry['evidence'] == 'research only'
        assert summary['passed'] and summary['warnings'] == [[], []]
        assert summary['sampling_cross_check_draws'] == [512, 512]
        assert len(set(plan['seeds'])) == 2
        for seed, key in zip(plan['seeds'], ('first', 'second')):
            a = card(key)
            assert a['seed'] == seed and a['state_hash'] == sha
            assert a['full_budget'] and a['qualified'] and a['status'] == 'pass'
            assert a['research']['verifier_commit'] == '4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba'
            assert a['sampling']['n_samples'] == 512 and abs(a['sampling']['z']) < 4
            assert (a['variance_total'] is None) == (label != 'res64')
            near(a['energy_total'], energy)
            near(entry['energy_total'], energy)
        print(label, energy, 'margin', TARGET-energy)


def full_vectors():
    gains, gaps = [], []
    for f in sorted((ROOT / 'one').glob('*.json')):
        a, b = read(f), read('twelve/' + f.name)
        assert a['instance'] == b['instance'] and a['seed'] == b['seed'] == 7830
        assert abs(a['exact']-a['reference']) < 1e-6 and a['defect'] < 1e-5
        for x, y in zip(a['parents'], b['parents'], strict=True):
            assert x['depth'] == y['depth']
            gains.append([x[k]['fraction'] for k in ('bound', 'line', 'var_min')])
            for k, key in [('line','line'), ('variance','var_min'), ('history','line')]:
                assert len(y[k]) == 13
                near(y[k][0][0], x['energy'])
                near(y[k][1][0], x[key]['energy'])
            gaps.append([(y[k][-1][0]-a['exact'])/x['initial_gap']
                         for k in ('line', 'variance', 'history')])
    assert len(gaps) == 21 and all(a > b for _, a, b in gains)
    assert all(0 <= h < min(a, b) for a, b, h in gaps)
    print('one-step median gains', list(map(median, zip(*gains))))
    print('final median gaps', list(map(median, zip(*gaps))))
    print('variance wins vs line', sum(b < a for a, b, _ in gaps),
          'median line/history', median(a/h for a, _, h in gaps))


def counts(rows):
    return [sum(x[0] > TOL for x in rows), sum(x[0] < -TOL for x in rows),
            sum(abs(x[0]) <= TOL for x in rows)]


def compressed():
    groups = {True: [], False: []}
    for directory in ('base', 're10', 're50', 'held10', 'held50'):
        results = []
        for f in sorted((ROOT / 'compressed' / directory).glob('*.json')):
            c = read(f)
            assert abs(c['exact']-c['reference']) < 1e-6 and c['defect'] < 1e-8
            assert c['backtrack'] == (directory != 'base')
            assert c['depth'] == (50 if directory.endswith('50') else 10)
            for t in c['trials']:
                a, b = t['line'], t['history']
                first = a['rows'][0]
                near(first['measured'], b['rows'][0]['measured'])
                retained = (first['energy']-first['measured'])/(first['energy']-first['ritz'])
                near(retained, t['retained'])
                assert (retained >= 0.5) == t['use_history']
                gap = first['energy']-c['exact']
                assert gap > 0
                for path in (a, b):
                    e = first['energy']
                    assert len(path['rows']) == 12
                    for r in path['rows']:
                        near(e, r['energy'])
                        assert r['accepted'] == (r['measured'] < e)
                        e = min(e, r['measured'])
                    near(e, path['final'])
                    assert e >= c['exact']-TOL
                result = (a['final']-b['final'], (a['final']-c['exact'])/gap,
                          (b['final']-c['exact'])/gap)
                results.append(result)
                if directory.startswith('held'):
                    groups[t['use_history']].append(result)
        assert len(results) == (24 if directory.startswith('held') else 36)
        print(directory, counts(results), 'median final gaps', list(map(median, zip(*results)))[1:])
    for decision, rows in groups.items():
        print('held out, choose history', decision, counts(rows))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    pairs()
    full_vectors()
    compressed()
