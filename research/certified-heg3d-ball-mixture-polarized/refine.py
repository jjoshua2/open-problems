"""Polarized local lambda/b search, with optional tight exact f normalization."""
from multi_ball import run_multi
from fractions import Fraction as Q
import json,math
best={}
for l in open('screen.log'):
 if not l.startswith('{'):continue
 d=json.loads(l)
 if 'id' in d and (d['id'] not in best or d['lower_endpoint']>best[d['id']]['lower_endpoint']):best[d['id']]=d
assert len(best)==17
for N in sorted({r['N'] for r in best.values()}):
 rows=[r for r in best.values() if r['N']==N]
 # Density-dependent positive compact lambda, all density rows still screened.
 diag=rows[0];mode=next(json.loads(l) for l in open('screen.log') if l.startswith('{') and (a:=json.loads(l)).get('diagnostics') and a['N']==N)
 D=10**8;sc=[Q(int(D*.999998*float(Q(s))/math.sqrt(v)),D) for s,v in zip(mode['scales'],mode['mode_norm_uppers'])]
 vals=sorted({Q(r['split'])+dv for r in rows for dv in [Q(-1,20),Q(-1,40),Q(0),Q(1,40),Q(1,20)] if Q(r['split'])+dv>0} | {Q(5,2),Q(13,5),Q(27,10),Q(14,5),Q(3)})
 bgrid=sorted(set(Q(bi,40) for bi in range(81)) | set(Q(bi,200) for bi in range(261)))
 print('tight scales, lambda grid',N,list(map(str,sc)),list(map(str,vals)),flush=True)
 run_multi(N,N,Q(6,5),vals,sc,bgrid=bgrid)
