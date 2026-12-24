"""Alternate orbital-support stretch only for four previous polarized no-wins."""
from multi_ball import run_multi
from fractions import Fraction as Q
import json
rows=json.load(open('predecessor_excluded.json'));assert len(rows)==4
for N in sorted({r['N'] for r in rows}):
 target_ids={r['id'] for r in rows if r['N']==N}
 vals=[Q(i,20) for i in range(25,41)]
 bgrid=[Q(i,200) for i in range(40,161)]
 for stretch in (Q(11,10),Q(23,20),Q(5,4),Q(13,10)):
  print('alternate stretch',N,str(stretch),sorted(target_ids),flush=True)
  run_multi(N,N,stretch,vals,bgrid=bgrid,target_ids=target_ids,tight_norm=True)
