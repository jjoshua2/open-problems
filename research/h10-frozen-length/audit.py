"""Rebuild the row-level summary. A catalog minimum is not a predictive rule."""
import csv
import hashlib
import json
import sys
from pathlib import Path


def linefile(name):
    with open(name) as f:
        return list(map(json.loads, f))


def rows(name, size):
    data = linefile(name)
    out = {x['instance']: x for x in data}
    assert len(data) == len(out) == size, name
    return out


def write(name, out):
    with open(name, 'w') as f:
        writer = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(out)


def validate():
    controls = linefile('controls.jsonl')
    assert len(controls) == 4
    for c in controls:
        state = Path(f"h10-{c['r']:g}.npz").read_bytes()
        assert hashlib.sha256(state).hexdigest() == c['sha256']
        assert abs(c['spin2']) < 1.e-8 and c['eri_error'] < 1.e-10
        assert abs(c['fci']-c['replay']['direct']) < 1.e-9
    pred = rows('predictions.jsonl', 44)
    replay = rows('replay.jsonl', 44)
    weights = rows('weighted.jsonl', 44)
    direct = rows('direct.jsonl', 8)
    weighted = rows('weighted-replay.jsonl', 20)
    full = rows('full.jsonl', 1)
    for name, table, mode in [('direct', direct, 'direct'), ('weighted', weighted, 'weighted'),
                              ('replay', replay, 'aligned'), ('full', full, 'aligned')]:
        for key, v in table.items():
            ref = (weights if mode=='weighted' else pred)[key]
            assert name == 'replay' or v['full_ao']
            assert abs(v['energy']-ref[mode]) < 1.e-9
            if mode == 'aligned':
                assert abs(v['det']-ref['det']) < 1.e-9
        print(name, len(table), max(abs(v['err']) for v in table.values()))
    supplement = {x['id']: x['E'] for x in linefile('../frozen-four/supplement.jsonl')}
    prior = {x['instance']: x for x in csv.DictReader(open('../frozen-four/comparison.csv'))}
    first = list(csv.DictReader(open('comparison.csv')))
    assert len(first) == len({r['instance'] for r in first}) == 44
    out = []
    for r in first:
        k = r['instance']
        p = pred[k]
        assert p['donor']==weights[k]['donor'] and p['ortho'] < 1.e-8
        e = dict(aligned=p['aligned'], direct=p['direct'], weighted=weights[k]['weighted'])
        item = dict(instance=k, donor=p['donor'], weight=weights[k]['weight'], **e,
                    det=p['det'], weighted_vs_full=e['aligned']-e['weighted'],
                    weighted_vs_direct=e['direct']-e['weighted'], weighted_vs_det=p['det']-e['weighted'])
        if r['listed']:
            target = float(r['listed'])
            assert float(prior[k]['listed']) == target
            if len(sys.argv)>1:
                cur = live[k]
                bv = cur['best_variational']
                assert bv['energy_per_site']==target and bv['method']=='HF'
                assert not bv['sigma_per_site'] and not cur['verifier']['supported']
            passes = {f'{m}_gap': target-y for m,y in e.items()}
            old = prior[k]['prior'] or ('previous pass' if int(prior[k]['clears']) else '')
            assert (k in weighted) == (passes['weighted_gap']>1.e-7)
            assert (k in direct) == (passes['direct_gap']>1.e-7 and not old)
            # Research inventory only. Preserve stronger prior estimates separately.
            methods = dict(**e, pair=float(prior[k]['estimate']))
            if k in supplement:
                methods['dmrg'] = supplement[k]
            best = min(methods, key=methods.get)
            item.update(listed=target, **passes, earlier=old,
                        fresh=int(not old and max(passes.values())>1.e-7),
                        catalog_method=best if k in weighted else '',
                        catalog=methods[best] if k in weighted else '')
        out.append(item)
    for m, count in [('aligned',6), ('direct',14), ('weighted',20)]:
        assert sum(x.get(m+'_gap',0)>1.e-7 for x in out)==count
    assert sum(x.get('fresh',0) for x in out)==8
    assert all(x['weighted_vs_full'] > 1.e-7 for x in out)
    write('summary.csv', out)
    print('Passed all checks. Eight newly covered rows.')


def holdout():
    records = linefile('holdout.jsonl')
    assert len(records) == 20
    out = []
    for i in range(10):
        p, w = records[2*i:2*i+2]
        r = (1.75, 2.05, 2.55, 3.25, 3.75)[i%5]
        n = (20,70)[i//5]
        key = f'Hchain/chain_{n}_O_R{r:g}_ccpvqz'
        assert key == p['instance'] == w['instance'] and p['donor']==w['donor']
        assert p['ortho'] < 1.e-8
        if len(sys.argv)>1:
            assert key not in live
        x = p['aligned']-w['weighted']
        y = p['direct']-w['weighted']
        sign = 1 if r <= 2.55 else -1
        out.append(dict(instance=key, donor=p['donor'], weight=w['weight'],
                        weighted=w['weighted'], full=p['aligned'], direct=p['direct'],
                        vs_full=x, vs_direct=y, predicted_vs_direct=sign,
                        full_correct=int(x>1.e-7), direct_correct=int(sign*y>1.e-7)))
    write('holdout.csv', out)
    print('Holdout', sum(x['full_correct'] for x in out), sum(x['direct_correct'] for x in out),
          'CPU', sum(x['cpu'] for x in records))


if __name__ == '__main__':
    if len(sys.argv)>1:
        live = {x['instance_id']: x for x in json.load(open(sys.argv[1]))['targets']}
    validate()
    if Path('holdout.jsonl').exists():
        holdout()
