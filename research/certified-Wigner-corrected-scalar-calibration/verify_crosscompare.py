"""Read-only exact cross-receipt overlap; no Ewald/target calculation."""
import json,hashlib
from pathlib import Path
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent
A=root/'wigner_corrected_scalar_lane_A';B=root/'wigner_corrected_scalar_lane_B'
aa=json.loads((A/'PHYSICAL-AUDIT.json').read_text());bb=json.loads((B/'PHYSICAL-AUDIT.json').read_text())
h=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
for d in (A,B):
 for row in (d/'PRECOMPARE.sha256').read_text().splitlines():
  hh,n=row.split('  ',1);assert h(d/n)==hh
ap=json.loads((A/'PRECOMPARE.json').read_text());bp=json.loads((B/'PRECOMPARE.json').read_text())
assert ap['status']==bp['status']=='PRECOMPARE_FROZEN_PASS' and aa['science_status']==bb['scientific_status']=='PASS'
a=aa['scalar_intervals'];b=bb['scalars']
pairs={'w':('w','w'),'G':('G','G'),'alpha':('alpha','alpha'),'k':('k','k'),'Jcompact':('Jcompact','Jcompact'),'Jout':('Jout','Joutside'),'Jtotal':('Jtotal','Jtotal'),'Uvertex':('vertex0','Uvertex')}
def iv(v):return tuple(map(F,v))
def ds(q,n,upper):
 t=q*10**n;i=-((-t.numerator)//t.denominator) if upper else t.numerator//t.denominator
 sig='-' if i<0 else '';v=abs(i);return f'{sig}{v//10**n}.{v%10**n:0{n}d}'
def enc(q):return [str(q[0]),str(q[1])]
def record(x,y,g):
 assert x[0]<=x[1] and y[0]<=y[1]
 z=(max(x[0],y[0]),min(x[1],y[1]));assert z[0]<=z[1],g
 if g in ('w','G','alpha','k','Jcompact'):assert x[1]-x[0]<=F(1,10**6) and y[1]-y[0]<=F(1,10**6)
 if g in ('alpha','k'):assert x[0]>0 and y[0]>0
 return {'A':enc(x),'B':enc(y),'intersection':enc(z),'width':str(z[1]-z[0]),'decimal_outward_12':[ds(z[0],12,False),ds(z[1],12,True)]}
res={k:record(iv(a[x]),iv(b[y]),k)for k,(x,y)in pairs.items()}
ar=[json.loads(l)for l in (A/'PHYSICAL.stdout').read_text().splitlines()];br=[json.loads(l)for l in (B/'PHYSICAL.stdout').read_text().splitlines()]
def norm_groups(x,which):
 if which=='A':return {('origin'if 'origin'in e['name']else'vertex'):{'real':e['real'],'recip':e['reciprocal'],'real_literal':e['literal_real'],'recip_literal':e['literal_reciprocal']}for e in x if e['event']=='groups'}
 return {e['name']:{'real':e['real'],'recip':e['recip'],'real_literal':e['real_literal'],'recip_literal':e['recip_literal']}for e in x if e['event']=='physical_groups'}
ag=norm_groups(ar,'A');bg=norm_groups(br,'B')
assert set(ag)==set(bg)=={'origin','vertex'}
for g in ag:
 for k in ag[g]:assert sorted(ag[g][k])==sorted(bg[g][k]),(g,k)
geomA=next(e for e in ar if e['event']=='constants');geomB=next(e for e in br if e['event']=='geometry')
def dy(x):return F(int(x['m']))*F(2)**x['e']
geometry={}
for k,v in geomB.items():
 if k=='event' or k not in geomA:continue
 geometry[k]=record(tuple(map(dy,geomA[k])),(dy(v['lo']),dy(v['hi'])),k)
assert len(geometry)>=5
assert len(aa['tail_rows'])==12
for row in aa['tail_rows']:assert iv(row['declared'])==(F(1,2**46),F(1,2**46)) and iv(row['bound'])[1]<=F(1,2**46)
assert len(bb['shell_totals']) in (6,12)
out={'status':'BLIND_OVERLAP_PASS','scope':'independently verified scalar signs only, no beta gamma/global comparison or quantum phase','A_precompare_sha256':h(A/'PRECOMPARE.sha256'),'B_precompare_sha256':h(B/'PRECOMPARE.sha256'),'A_audit_sha256':h(A/'PHYSICAL-AUDIT.json'),'B_audit_sha256':h(B/'PHYSICAL-AUDIT.json'),'A_panels':aa['panels'],'B_panels':bb['queue']['evaluated'],'A_leaves':aa['leaves'],'B_leaves':bb['queue']['leaves'],'exact_group_counts':{g:{k:len(v)for k,v in ag[g].items()}for g in ag},'geometry':geometry,'intervals':res}
assert out==json.loads((Path(__file__).resolve().parent/'CROSSCOMPARE.json').read_text())
print('Exact crosscomparison PASS',h(Path(__file__).resolve().parent/'CROSSCOMPARE.json'))
