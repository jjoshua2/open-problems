from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import json, multi_ball as m
import sys
rows=json.loads(Path('registry.json').read_text())['certificates'];rows=[x for x in rows if len(sys.argv)==1 or x['N'] in set(map(int,sys.argv[1:]))]; groups=defaultdict(list)
for x in rows:groups[(x['kind'],x['N'],x['Nup'],x['stretch'],x['finite_norm_and_tail']['shape'],tuple(x['scales']))].append(x)
orig=(m.active_base,m.Cself,m.Cback)
for (kind,N,up,stretch,shape,scales),r in groups.items():
 m.active_base,m.Cself,m.Cback=orig if kind=='mixture' else ([(Q(1),Q(1))],Q(3,5),Q(3,10))
 select=defaultdict(dict)
 for x in r:select[x['split']][x['id']]=x['b']
 m.run_multi(N,up,Q(stretch),[Q(s) for s in select],selected_scales=scales,selected_rows=select,target_ids={x['id'] for x in r},tight_norm=True,shape=shape)
