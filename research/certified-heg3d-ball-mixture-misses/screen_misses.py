"""Tighter strict f-mode normalization tests on exactly three original excluded cells."""
from multi_ball import run_multi
from fractions import Fraction as Q
import json,math
rows=json.load(open('predecessor_excluded.json'));assert len(rows)==3
for r in rows:
 N=r['N'];U=r['Nup'];assert U==N//2
 d=r['finite_norm_and_tail'];D=10**8
 sc=[Q(int(D*.999998*float(Q(s))/math.sqrt(v)),D) for s,v in zip(r['scales'],d['mode_norm_uppers'])]
 if N<100:
  vals=[Q(i,100) for i in range(150,171,2)]
  bgrid=[Q(i,1000) for i in range(450,551,2)]
 else:
  vals=[Q(i,1000) for i in range(995,1051,5)]+[Q(1025,1000)]
  vals=sorted(set(vals))
  bgrid=[Q(i,1000) for i in range(970,1031,2)]
 print('tight scales, lambda grid',r['id'],list(map(str,sc)),list(map(str,vals)),flush=True)
 run_multi(N,U,Q(1),vals,sc,bgrid=bgrid,target_ids={r['id']})
