"""Audit the recorded short timing comparisons without running the state."""
from pathlib import Path
import json
import math
import statistics


def check(file):
    rows = [json.loads(l) for l in Path(file).read_text().splitlines()]
    assert [(r['sites'], r['mode']) for r in rows] == [(n,m) for n in (64,96) for m in ('PT','plain')]
    for r in rows:
        assert (r['chains'],r['replicas']) == ((256,16) if r['mode'] == 'PT' else (1024,1))
        assert r['sweeps'] == 8
        times = r['times']
        assert [t['method'] for t in times] == ['ordinary','guide','guide','ordinary']
        for arm in ('ordinary','guide'):
            selected = [t for t in times if t['method']==arm]
            assert len({t['end_sha256'] for t in selected}) == 1
            assert all(0 < t['changed'] <= r['chains'] * r['replicas'] for t in selected)
            assert all(math.isfinite(t['seconds']) and t['seconds'] > 0 for t in selected)
            assert r[arm+'_s'] == statistics.median(t['seconds']/8 for t in selected)
        a, b = r['ordinary_s'], r['guide_s']
        assert r['steady_ratio'] == a/b and r['projected_ratio'] == 4096*a/(4096*b+16*a)
    return rows


def ratios(rows):
    for n in (64,96):
        a,b = [sum(r[method+'_s'] for r in rows if r['sites']==n) for method in ('ordinary','guide')]
        yield 4096*a/(4096*b + 16*a)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O or PYTHONOPTIMIZE.")
    base = check('guided/timing.jsonl')
    solo = check('guided/timing-solo.jsonl')
    for x,y in zip(base,solo):
        for key in ('seed','start_sha256'):
            assert x[key] == y[key]
        assert [t['end_sha256'] for t in x['times']] == [t['end_sha256'] for t in y['times']]
    print('Projected burn-only ratios for pyrochlore 64, shuriken 96')
    print('Shared', *ratios(base))
    print('Solo', *ratios(solo))
