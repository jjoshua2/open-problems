"""Bounded local lambda and omitted p refinement on actual tested sizes only."""
from multi_old import run_multi
from fractions import Fraction as Q
import json
s={}
for l in open('screen.log'):
 if not l.startswith('{'):continue
 try:d=json.loads(l)
 except:continue
 if 'id' in d:
  k=(d['id'],d['kernel'])
  if k not in s or d['lower_endpoint']>s[k]['lower_endpoint']:s[k]=d
for N in (26,42,58):
 rows=[r for (id,k),r in s.items() if k=='compact' and r['N']==N]
 assert rows
 # refine around actual favored p, with bounded combinations. For low-density rs50 near missed shell floor,
 # include the broad compact scale around the standalone electrostatic minimum.
 opts=sorted({Q(r['stretch']) for r in rows})
 # choose at most two most frequently selected p, one midpoint below/above by .025
 from collections import Counter
 ct=Counter(Q(r['stretch']) for r in rows)
 mids=[]
 for p,n in ct.most_common(2):
  mids.extend([p-Q(1,40),p+Q(1,40)])
 # p already on old grid; use at most 4 new rational stretch values per size. Curate lambda via all bests ±.075.
 compact=sorted({Q(r['split'])+x for r in rows for x in [Q(-3,40),Q(3,40)] if Q(r['split'])+x>0})
 gauss=sorted({Q(s[r['id'],'gaussian']['split'])+x for r in rows for x in [Q(-1,40),Q(1,40)] if Q(s[r['id'],'gaussian']['split'])+x>0})
 # Bound additional parameter work by at most one midpoint per frequently selected stretch.
 for p in sorted(set(mids[::2]+mids[1::2]))[:2]:
  print('refine',N,str(p),list(map(str,compact)),list(map(str,gauss)),flush=True)
  run_multi(N,p,compact,gauss)
