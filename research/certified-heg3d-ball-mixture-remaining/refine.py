"""Local rational lambda refinement centered on each row's strongest coarse certificate."""
from fractions import Fraction as Q
from multi_ball import run_multi
import json
best={}
for l in open('screen.log'):
 if not l.startswith('{'):continue
 d=json.loads(l)
 if 'id' in d and (d['id'] not in best or d['lower_endpoint']>best[d['id']]['lower_endpoint']):best[d['id']]=d
assert len(best)==18
for N in sorted({r['N'] for r in best.values()}):
 rows=[r for r in best.values() if r['N']==N]
 # Choose two fine perturbations either side. Recompute b grid, preserve all controls.
 vals=sorted({Q(r['split'])+dv for r in rows for dv in [Q(-1,20),Q(-1,40),Q(1,40),Q(1,20)] if Q(r['split'])+dv>0} | ({Q(99,100),Q(101,100),Q(199,200),Q(201,200)} if any(Q(r["rs"])==1 and r["gain_over_prior_floor"]<0.001 for r in rows) else set()))
 print('refinement scales',N,list(map(str,vals)),flush=True)
 bgrid=sorted(set(Q(bi,40) for bi in range(81)) | set(Q(bi,200) for bi in range(261)))
 run_multi(N,N//2,Q(1),vals,bgrid=bgrid)
