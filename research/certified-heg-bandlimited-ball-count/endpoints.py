from fractions import Fraction as F
import json,sys
from pathlib import Path
D=json.loads(Path('anchors.json').read_text());C={2:F('1106103066708001/1000000000000000'),3:F('898334428208/1000000000000')}
pi=F('3.141592653589793238462643383279')
src={r['id']:r for r in D['sources']}
def ceil(x):return F(-((-x.numerator*10**12)//x.denominator),10**12)
def rows(d,r,scope):
 c=F(r['c']);delta=C[d]-c;assert delta>=0
 for box in D['rows']:
  if box['d']!=d:continue
  R=F(box['R']);mu=F(box['mean_lower']);v=delta*F(box['factor'])
  if scope=='finite':
   n=src[r['id']]['N'];assert src[r['id']]['ok']
   if 4*R*R>=pi*n:
    yield dict(id=r['id'],R=str(R),scope=scope,d=d,reason='radius exceeds conservative injectivity',state='nontransfer');continue
  k=(R**d//20)
  def cap(k):
   if mu<=k:return F(1)
   return ceil(v/(v+(1-F(k)/mu)**2))
  yield dict(**{k:r[k]for k in ('id','rs','pol','c')if k in r},scope=scope,d=d,R=str(R),variance_relative_upper=str(ceil(v)),mu_lower=str(mu),k=int(k),void_cap=str(cap(0)),low_count_cap=str(cap(k)))
res=[x for d,rr,scope in [(2,D['anchors2']['finite'],'finite'),(2,D['anchors2']['tdl'],'TDL'),(2,[dict(rs='infty',c='1.106102586708')],'dilute'),(3,D['anchors3'][:-1],'TDL'),(3,D['anchors3'][-1:],'dilute')]for r in rr for x in rows(d,r,scope)]

# Compact table with separate c anchor manifest; duplicate fractions omitted.
res=[[r.get('id') or f"{r['scope']}:{r['d']}:{r['rs']}:{r.get('pol','-')}",r['R'],r.get('state','ok'),r.get('variance_relative_upper'),r.get('k'),r.get('void_cap'),r.get('low_count_cap')]for r in res]
for kind in ('finite','tdl'):
 selected=[r for r in res if (r[0].startswith('HEG2D/') if kind=='finite' else not r[0].startswith('HEG2D/'))]
 assert selected==json.loads(Path(kind+'_results.json').read_text())
 print(kind,len(selected),'PASS')
