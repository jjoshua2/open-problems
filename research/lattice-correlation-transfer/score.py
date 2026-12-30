"""Score frozen predictions, including controlled donor and rule comparisons."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from transfer import GRID, prepare, table, predict, write


def targets(api):
    live = json.load(open(api))
    by = {v['instance_id']:v for v in live['targets']}
    wanted = set(x['instance'] for x in csv.DictReader(open('predictions.csv')))
    rows = []
    for key in sorted(wanted & by.keys()):
        item = by[key]
        best = item['best_variational']
        rows.append(dict(instance=key, listed=best['energy_per_site'], sigma=best['sigma_per_site'],
                         method=best['method'], supported=item['verifier']['supported'],
                         built=live['built'], url=item['url']))
    assert len(rows)==15
    write('targets.csv',rows)


def overlap_diagnostic(row):
    # Post hoc extension. If one donor is lower at both ends, keep that one.
    # Otherwise use fidelity to interpolate between w and its nearer endpoint.
    d = json.load(open('raw/'+row['run']+'.json'))
    S,L,R = prepare(d)
    w,x = row['weight'],row['fraction']
    if row['penalty_left']<=0<row['penalty_right']:
        y = 1.
    elif row['penalty_right']<=0<row['penalty_left']:
        y = 0.
    else:
        F = min(S[0,1]**2,1.)
        y = F*w+(1-F)*float(w>.5)
    v = np.array([1.-y,y])
    return y, (v @ ((1-x)*L+x*R) @ v)/(v @ S @ v)


def compare(output, rows, diagnostic=False):
    best = {x['instance']:x for x in csv.DictReader(open('targets.csv'))}
    prev = {x['instance']:x for x in csv.DictReader(open('../frozen-four/comparison.csv'))}
    result = []
    for x in rows:
        key = x['instance']
        est = x['adaptive']
        row = dict(instance=key, run=x['run'], D=x['D'], nearest=x['nearest'], plain=x['plain'],
                   adaptive=est, vs_nearest=x['nearest']-est, vs_plain=x['plain']-est,
                   weight=x['weight'], overlap=x['signed_overlap'], fallback=x['fallback'],
                   previous=prev.get(key,{}).get('estimate',''), listed='', threshold='', gap='',
                   clears='', plain_clears='', nearest_clears='')
        if diagnostic:
            row['guard_weight'],row['guard'] = overlap_diagnostic(x)
            row['guard_gap']=''
        if key in best:
            target = best[key]
            bar = float(target['listed'])
            gate = max(1.e-7,2*float(target['sigma'] or 0))
            row.update(listed=bar, threshold=gate, gap=bar-est,
                       clears=int(bar-est>gate), plain_clears=int(bar-x['plain']>gate),
                       nearest_clears=int(bar-x['nearest']>gate))
            if diagnostic:
                row['guard_gap']=bar-row['guard']
        result.append(row)
    write(output,result)
    board = [r for r in result if r['listed']!='']
    for subset in [board,result]:
        print(output,len(subset),'better than nearest, plain, previous',*[sum(
            r[k]!='' and float(r[k])-r['adaptive']>1.e-7 for r in subset) for k in ('nearest','plain','previous')])
    print('passes', [r['instance'] for r in board if r['clears']])
    return result


def sensitivity(label):
    tests = []
    for name in ['chain','ring1','ring2','ring3','ring4','ring6']:
        path = Path('raw',name+label+'.json')
        d = json.loads(path.read_text())
        prefix,_ = GRID[name]
        t = 8. if name=='chain' else int(name[-1])/10
        tests.append(dict(instance=prefix+f'{t:g}',run=path.stem,D=d['D'],coupling=t,**predict(d,t)))
    write('predictions-'+label+'.csv',tests)
    compare('comparison-'+label+'.csv',tests)


if __name__=='__main__':
    if len(sys.argv)>1:
        targets(sys.argv[1])
    frozen = list(csv.DictReader(open('predictions.csv')))
    fresh = list(table(GRID))
    assert len(fresh)==len(frozen)==23
    for a,b in zip(frozen,fresh):
        assert a['instance']==b['instance']
        for field in ('plain','nearest','adaptive','weight'):
            assert abs(float(a[field])-b[field])<1.e-13
    compare('comparison.csv',fresh,True)
    for label in ['big','small']:
        if all(Path('raw',n+label+'.json').exists() and Path('raw',n+label+'.json').stat().st_size
               for n in ['chain','ring1','ring2','ring3','ring4','ring6']):
            sensitivity(label)
