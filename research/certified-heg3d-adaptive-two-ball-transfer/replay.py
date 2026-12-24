import multi_ball as m
import json
from fractions import Fraction as Q
from collections import defaultdict
g=defaultdict(dict)
for x in json.load(open('registry.json'))['certificates']:
 k=(x['N'],x['Nup'],x['stretch'],tuple(x['scales']))
 g[k].setdefault(x['split'],{})[x['id']]=x['b']
for (n,u,p,s),ss in g.items():
 m.run_multi(n,u,Q(p),[tuple(map(Q,k.split(':'))) for k in ss],selected_scales=s,selected_rows=ss,target_ids={i for d in ss.values() for i in d},tight_norm=True)
