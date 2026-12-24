from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import json, multi_ball as m
m.active_base=[(Q(1),Q(1))];m.Cself=Q(3,5);m.Cback=Q(3,10)
rows=json.loads(Path('registry.json').read_text())['certificates'];groups=defaultdict(list)
for x in rows:groups[(x['N'],x['Nup'],x['stretch'],tuple(x['scales']))].append(x)
for (N,up,stretch,scales),r in groups.items():
 sel=defaultdict(dict)
 for x in r:sel[x['split']][x['id']]=x['b']
 m.run_multi(N,up,Q(stretch),[Q(s) for s in sel],selected_scales=scales,selected_rows=sel,target_ids={x['id'] for x in r},tight_norm=True)
