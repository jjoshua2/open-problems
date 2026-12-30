"""Check the original evidence offline. Pass the pinned verifier checkout and arm names."""
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent
V = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(V))
from op_verify import combine
from qrec_verify import research as R


def read(path):
    return json.loads(path.read_bytes())


def check(arm):
    d = HERE / arm
    request = read(PACKAGE / 'run-20261230.json')
    for name, (size, digest) in read(d / 'files.json').items():
        raw = (d / name).read_bytes()
        assert len(raw) == size and hashlib.sha256(raw).hexdigest() == digest, name
    plan = read(d / 'plan.json')
    meta = plan['provenance']
    instance = 'pyrochlore-2x2x4_64_P' if arm == '64-2' else 'shuriken_96_P'
    inst = read(V / 'instances' / 'Heisenberg' / (instance + '.json'))
    assert plan['instance_id'] == inst['instance_id']
    assert plan['mode'] == 'research' and plan['seeds'] == request['seeds'][arm]
    assert plan['spin_hybrid'] and plan['spin_diagnostics'] and plan['max_hours'] == 4
    assert meta['verifier_commit'] == request['runtime'] and meta['verifier_sha256'] == R.source_digest()
    assert meta['instance_sha256'] == R.fingerprint(inst)
    assert meta['checkpoint_sha256'] == R.file_digest(PACKAGE / 'checkpoints' / ('host-' + arm + '.dat'))
    assert read(d / 'logpsi.log')['pass'] and read(d / 'upstream-logpsi.log')['pass']
    cards = []
    issues = []
    for name, seed in zip(('first', 'second'), plan['seeds']):
        path = d / (name + '.json')
        if not path.exists():
            print(arm, name, 'no card')
            continue
        c = read(path)
        assert c['variant'] == name and c['seed'] == seed and c['research'] == meta
        problems = R.audit_card(inst, c, name)
        issues.extend(problems)
        print(arm, name, c['status'], c['n_samples'], 'audit', problems, 'unreliable sigma', R.unreliable_sigma(c))
        report = read(d / (name + '.diagnostics.json'))
        assert report['seed'] == seed and report['mode'] == 'observe' and report['provenance'] == meta
        print('stability', report.get('tail_stability'))
        # Each group's mean describes this block only. Sample counts are cumulative.
        parts = []
        n = 0
        for b in report['blocks']:
            groups = b['block_groups'].values()
            block_mean = sum(g['mean'] * g['chains'] for g in groups) / sum(g['chains'] for g in groups)
            parts.append((b['samples'] - n, block_mean))
            n = b['samples']
        if n and c.get('energy_per_site') is not None:
            total = sum(count * mean for count, mean in parts)
            assert n == c['n_samples'] and abs(total/n - c['energy_per_site']) < 1e-11
            if len(parts) > 1:
                loo = [(total-count*mean)/(n-count) for count, mean in parts]
                print('all blocks', total/n, 'omit-one range', min(loo), max(loo))
        cards.append(c)
    summary = read(d / 'summary.json')
    if (d / 'entry.json').exists():
        assert len(cards) == 2 and not issues
        assert all(c['full_budget'] and c['qualified'] and c['n_samples'] == 65536 for c in cards)
        entry = read(d / 'entry.json')
        assert combine(inst, *cards) == entry
        assert summary['passed'] == (entry['verified'] and entry['claim_ready'] and not entry['problems'])
        for k in ('energy_per_site', 'sigma_per_site', 'agreement_sigmas', 'unreliable_sigma_seeds'):
            assert entry[k] == summary[k]
    else:
        assert summary['passed'] is False and summary['second_skipped']
        assert summary['failed_stage'] == 'first' and summary['returncode'] == 3
        assert len(cards) == 1 and not cards[0]['qualified'] and issues
        assert set(issues).issubset(summary['problems'])
        stop, burn, n = {'96-1': ('time_cap', 4112, 16384),
                         '96-2': ('time_cap_in_burn_in', 3524, 0)}[arm]
        assert summary['stop'] == cards[0]['stop'] == stop and cards[0]['n_burn'] == burn
        assert summary['n_samples'] == cards[0]['n_samples'] == n
        assert (cards[0].get('energy_per_site') is None) == (n == 0)
    print(arm, 'original pair passed:', summary['passed'], 'problems:', summary.get('problems'))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use ordinary Python with assertions enabled.')
    for arg in sys.argv[2:] or sorted(p.name for p in HERE.iterdir() if (p / 'files.json').exists()):
        check(arg)
