"""Replay only selected exact rational witnesses, no numerical amplitude/scale optimization."""
import json,sys,io,contextlib
from fractions import Fraction as Q
from pathlib import Path
from run import run
R=json.load(open(Path(__file__).parent/'registry.json'))
rows={d['id']:d for d in R['certificates']}
if len(sys.argv)>1:
 rows={k:v for k,v in rows.items() if k in sys.argv[1:] or str(v['N']) in sys.argv[1:]}
assert rows
groups={}
for k,v in rows.items():
 key=(v['N'],v['Nup'],v['stretch'],v['split'],tuple(v['scales']));groups.setdefault(key,{})[k]=v
for (n,u,p,a,scales),g in groups.items():
 with contextlib.redirect_stdout(io.StringIO()) as buf:
  run(n,Q(1),Q(0),Q(p),Q(a),u,n-u,{k:v['b'] for k,v in g.items()},scales)
 s=buf.getvalue();print(s,end='')
 found={x['id']:x for l in s.splitlines() if l.startswith('{') and 'id' in (x:=json.loads(l))}
 assert set(found)==set(g)
 for k,v in g.items():assert Q(found[k]['lower_rational'])>=Q(v['lower_rational'])
print(len(rows),'exact selected finite floors independently replayed')
