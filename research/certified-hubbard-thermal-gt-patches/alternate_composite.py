from intervals import *
import json
r=json.load(open('rows.json'));c=json.load(open('combined.json'))
g={2:F('-1.354463625'),4:F('-1.08778831'),8:F('-.68915834'),12:F('-.49138667')}
def floor9(x):return F(x*10**9//1,10**9)
def bound(q,new):
 u=q['U'];t=F(q['T'])
 a=F(u,2)-t*log(2+2*exp(F(u,2)/t)).upper()-F(81056947,50000000)
 cols=['lower_scaled_plaquette','lower_ground_entropy','same_mu_lower_2x2']+(['lower_4x2','lower_3x3']if new else [])
 return max(floor9(a),*(F(q[k])for k in cols))
for p in c:
 u=p['U'];t=F(p['T']); candidates=[q for q in r if q['U']==u and F(q['T'])>=t]
 old,new=[max(g[u]+t/F(q['T'])*(bound(q,new)-g[u])for q in candidates)for new in (False,True)]
 assert F(p['old_combined'])==floor9(old) and F(p['new_combined'])==floor9(new)
 assert F(p['gain'])==floor9(new-old)
 assert p['strict']==(floor9(new)>floor9(old))
 assert (F(p['upper'])==min(F(q[k])for q in candidates if F(q['T'])==t for k in ('upper_plaquette','upper_dimer')))
print("PASS exact 16 composite endpoints and 13 gains")
