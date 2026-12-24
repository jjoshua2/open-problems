"""Independently replay selected exact rational f-scales and b values, no screening."""
from multi import run_multi
from fractions import Fraction as Q
import json,io,contextlib
from pathlib import Path
r=json.load(open('registry.json'));rows={d['id']:d for d in r['certificates']}
assert rows
scales=next(iter(rows.values()))['scales'];assert all(x['scales']==scales for x in rows.values())
by={}
for id,d in rows.items():by.setdefault(d['split'],{})[id]=d['b']
with contextlib.redirect_stdout(io.StringIO()) as b:
 run_multi(246,123,Q(1),[Q(s) for s in by],scales,by)
s=b.getvalue();print(s,end='')
found={d['id']:d for l in s.splitlines() if l.startswith('{') and 'id' in (d:=json.loads(l))}
assert set(found)==set(rows)
for k in rows:assert Q(found[k]['lower_rational'])>=Q(rows[k]['lower_rational'])
print(len(rows),'selected exact N246 floors replayed')
