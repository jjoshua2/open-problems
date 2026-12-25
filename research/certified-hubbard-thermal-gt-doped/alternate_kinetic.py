from intervals import *
from bisect import bisect_left,bisect_right
import json
# Alternative grid: 8192 cell one-dimensional prefix, monotone exact directed interval lower.
# Mixed cell mean absolute displacement gives h rather than worst 2h.
M=8192
E=[-2*cos(PI*F(j,M))for j in range(M+1)]
G=[-2*cos(PI*F(2*j+1,2*M))for j in range(M)]
l=[e.l for e in G];pref=[0]
for v in l:pref.append(pref[-1]+v)
assert l==sorted(l) and [v.l for v in E]==sorted(v.l for v in E) and [v.u for v in E]==sorted(v.u for v in E)
for r in json.load(open('prior_kinetic_floors.json')):
 n=F(r['n']);mu=F(r['mu'])
 if n not in [F(3,10),F(3,5),F(7,8)]:continue
 x=mu*D;v=F(0);mixed=0
 for i,k in enumerate(l):
  j=bisect_left(l,x-k);v+=j*(k-x)+pref[j]
  lo=bisect_right([w.u for w in E[1:]],x-E[i+1].u) if False else 0
 # separate arrays for mixed count
 up=[w.u for w in E[1:]];down=[w.l for w in E[:-1]]
 for i in range(M):
  noccupied=bisect_right(up,x-up[i]);nempty=M-bisect_left(down,x-down[i]);assert noccupied+nempty<=M
  mixed+=M-noccupied-nempty
 h=PI.upper()/M
 # per pure cell midpoint avg error h²/6 (2 each coordinate curvature); mixed mean 2 E|dx|+2 E|dy|=h
 lb=mu*n+2*v/(D*M*M)-2*(h*h/6+h*F(mixed,M*M))
 assert lb>=F(r['lower'])
 print(n,'alternate mixed',mixed,'floor passes',float(lb),flush=True)
print('PASS independent tighter kinetic lower for all 3')
