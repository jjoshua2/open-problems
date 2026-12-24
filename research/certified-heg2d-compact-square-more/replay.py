from old_car import run
from fractions import Fraction as Q
import json,contextlib,io
import sys
r=json.load(open('registry.json'))['certificates'];r=[d for d in r if (len(sys.argv)==1 or (sys.argv[1]=='equal' and d['Nup']==d['Ndn']) or (sys.argv[1]=='polar' and d['Ndn']==0))];assert r
for d in r:
 with contextlib.redirect_stdout(io.StringIO()) as b:
  run(d['N'],Q(1),Q(d['scale']),Q(d['stretch']),Q(d['split']),d['Nup'],d['Ndn'],selected={d['id']:d['b']})
 s=b.getvalue();print(s,end='',flush=True)
 rows=[json.loads(l) for l in s.splitlines() if l.startswith('{')]
 found=[x for x in rows if x.get('id')==d['id']]
 assert len(found)==1 and Q(found[0]['lower_rational'])>=Q(d['lower_rational'])
 print('exact compact selected replay',d['id'],flush=True)
