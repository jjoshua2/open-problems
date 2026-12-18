"""Retain paired diagnostics and fitted weights. Exclude redundant self-comparisons."""
from pathlib import Path
import json
r=Path('return')
out=r/'data'
out.mkdir(exist_ok=True)
frozen=json.loads((r/'frozen.json').read_text())
def clean(path):
    d=json.loads(path.read_text(),parse_constant=lambda x:None)
    if 'labels' in d and 'by_trial' in d:
        # All pair comparisons already include the main contrasts.
        d={k:d[k] for k in d if k not in ('banks','controls_vs_primary_se')}
    return d
def write(key,d):
    (out/(key+'.json')).write_text(json.dumps(d,separators=(',',':'),allow_nan=False)+'\n')
for key in ('direct','direct3','ctrl','back','geometry','shells','joint','transfer','slope'):
    a={f.stem[len(key)+1:]:clean(f) for f in sorted((r/'checks').glob(key+'_*.json'))}
    if a:write(key,a)
for name in ('contraction','parity','audit','timing','probes'):
    write(name,clean(r/'checks'/(name+'.json')))
write('confirmation',{k:clean(r/'checks'/(k+'.json')) for k in frozen})
write('models',{p.stem:{order:q['models'] for order,q in clean(p).items()} for p in sorted((r/'screen').glob('*.json'))})
