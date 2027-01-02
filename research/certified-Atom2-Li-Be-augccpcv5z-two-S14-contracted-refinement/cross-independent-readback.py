#!/usr/bin/env python3
"""Read-only exact cross after independent actual A/B PASS."""
import pathlib,json,hashlib
from fractions import Fraction as F
T=pathlib.Path('/tmp');stem='Atom2-Li-Be-augccpcv5z-two-S14-contracted-fixed-upper-refinement';D=1<<256
A=T/(stem+'-LaneA-actual-20270102');B=T/(stem+'-LaneB-actual-20270102')
H=lambda b:hashlib.sha256(b).hexdigest()
def J(p):return json.loads(p.read_bytes())
def ck(v,r):
 if not v:raise RuntimeError(r)
ck(H((A/'TARGET.json').read_bytes())=='c8c8c930a5a3f85c3a1e57f76b9fac446a6cb4d1a76bf020a44c1bb8a2dd7d65','A target')
ck(H((B/'TARGET.json').read_bytes())=='947cd7270833cb47425bbb327dc82119e359e19aea03c9b688309b43f149f12d','B target')
out=[]
for i in range(2):
 ap=A/f'ROW-{i}.json';bp=B/f'ROW-{i}.json';a=J(ap);b=J(bp)
 for k in ('id','index','N','Z','N_up','N_dn','basis','source_git','source_sha','section_sha','lower','prior_upper','factor','status'):
  ck(a[k]==b[k],'common metadata '+k)
 for k in ('exponents','coefficients'):ck(a['proof'][k]==b['proof'][k],'literal signed shells')
 for k in ('main','pin'):ck((A/f'SOURCE-{i}-{k}.json').read_bytes()==(B/f'SOURCE-{i}-{k}.json').read_bytes(),'literal raw source twins')
 x,y=[tuple(map(int,z['proof']['energy_interval']))for z in (a,b)]
 ck(max(x[0],y[0])<=min(x[1],y[1]),'common interval overlap');hull=F(max(x[1],y[1])-min(x[0],y[0]),D)
 ck(hull<=F(1,10**8),'common interval width')
 ups=[F(z['upper_total'])for z in (a,b)];U=max(ups);L=F(a['lower']);old=F(a['prior_upper'])
 ck(a['factor']==1 and a['status']=='VALID' and U>=L and old-U>=F(1,2),'conservative material/lower gate')
 for z,(lo,hi),u in zip((a,b),(x,y),ups):
  ck(F(z['upper_physical'])==u and u==F(-((-hi*10**9)//D),10**9),'outward tick')
 out.append(dict(id=a['id'],source_git=a['source_git'],source_sha=a['source_sha'],section_sha=a['section_sha'],factor=1,lower=str(L),prior_upper=str(old),A_upper=str(ups[0]),B_upper=str(ups[1]),upper_total=str(U),upper_physical=str(U),gain=str(old-U),A_interval_ticks=a['proof']['energy_interval'],B_interval_ticks=b['proof']['energy_interval'],hull_width=str(hull),overlap=True,material=True,A_row_sha=H(ap.read_bytes()),B_row_sha=H(bp.read_bytes())))
print(json.dumps(dict(status='PASS',scope=stem,rows=out,qualified_count=2,material_count=2),sort_keys=True,separators=(',',':')))
