"""Verify exact selected replay and independent elementary finite baseline audits."""
import json,glob
from fractions import Fraction as Q
rows={d['id']:d for d in json.load(open('registry.json'))['certificates']};assert rows
got={}
for l in open('replay.log'):
 if not l.startswith('{'):continue
 d=json.loads(l)
 if 'id' in d:got[d['id']]=d
assert set(got)==set(rows)
for k,d in rows.items():
 g=got[k];assert Q(g['lower_rational'])>=Q(d['lower_rational']) and g['scales']==d['scales'] and g['split']==d['split'] and g['b']==d['b'] and g['stretch']==d['stretch']
seen=set()
for f in sorted(glob.glob('audit_norm_geometry_*.json')):
 d=json.load(open(f))
 for id,p in d['elementary_baseline'].items():
  assert Q(p['lower_rational'])==Q(rows[id]['elementary_baseline_rational'])
  assert Q(rows[id]['lower_rational'])>Q.from_float(p['upper_diagnostic'])
  seen.add(id)
assert seen==set(rows)
print(len(rows),'selected exact floors reproduced; all independent elementary rational floors matched and beaten')
