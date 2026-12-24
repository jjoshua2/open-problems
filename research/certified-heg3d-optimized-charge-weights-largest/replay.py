import multi_ball as m,json
from fractions import Fraction as Q
from collections import defaultdict
candidates=json.load(open('numerical_candidates.json'));best={}
for x in candidates:
 if x['gain']>2e-6 and (x['id'] not in best or x['gain']>best[x['id']]['gain']):best[x['id']]=x
g=defaultdict(dict)
for x in best.values():
 k=(x['N'],x['Nup'],x['stretch']); key=';'.join(r+':'+w for r,w in x['density'])
 g[k].setdefault(key,{})[x['id']]=x['b']
for (n,u,p),ss in g.items():
 m.run_multi(n,u,Q(p),[[tuple(map(Q,term.split(':'))) for term in k.split(';')] for k in ss],selected_rows=ss,target_ids={i for d in ss.values() for i in d},tight_norm=True)
