"""One bounded alternative exact rational f-scale normalization for N114.
The numerical choice is noncertifying; run_multi strictly verifies every norm.
"""
from multi_ball import run_multi
from fractions import Fraction as Q
import json,math
best={};diag=None
for path in ['screen.log','refine.log']:
 for l in open(path):
  if not l.startswith('{'):continue
  d=json.loads(l)
  if d['N']!=114:continue
  if d.get('diagnostics'):diag=d
  elif 'id' in d and (d['id'] not in best or d['lower_endpoint']>best[d['id']]['lower_endpoint']):best[d['id']]=d
assert len(best)==6 and diag
D=10**8;sc=[Q(int(D*.999998*float(Q(s))/math.sqrt(v)),D) for s,v in zip(diag['scales'],diag['mode_norm_uppers'])]
print('tighter norm scales',list(map(str,sc)),flush=True)
vals=sorted({Q(r['split']) for r in best.values()}|{Q(x,1000) for x in range(991,1001)})
bgrid=sorted(set(Q(r['b']) for r in best.values()) | {Q(x,1000) for x in range(990,1006)} | {Q(x,200) for x in range(0,261)})
run_multi(114,57,Q(1),vals,sc,bgrid=bgrid)
