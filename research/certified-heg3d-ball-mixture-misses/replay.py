from multi_ball import run_multi
from fractions import Fraction as Q
import json,io,contextlib
r=json.load(open('registry.json'));rows={d['id']:d for d in r['certificates']};assert rows
for N,scales in sorted({(d['N'],tuple(d['scales'])) for d in rows.values()}):
 rr={k:d for k,d in rows.items() if d['N']==N and tuple(d['scales'])==scales};assert all(d['stretch']=='1' for d in rr.values())
 by={}
 for id,d in rr.items():by.setdefault(d['split'],{})[id]=d['b']
 with contextlib.redirect_stdout(io.StringIO()) as b:run_multi(N,N//2,Q(1),[Q(s) for s in by],scales,by)
 s=b.getvalue();print(s,end='',flush=True)
 found={d['id']:d for l in s.splitlines() if l.startswith('{') and 'id' in (d:=json.loads(l))}
 assert set(found)==set(rr)
 for k in rr:assert Q(found[k]['lower_rational'])>=Q(rr[k]['lower_rational'])
 print(len(rr),'selected exact floors replayed for',N,flush=True)
