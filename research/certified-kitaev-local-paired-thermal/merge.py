from decimal import Decimal as D,Context,ROUND_FLOOR,ROUND_CEILING
import json,sys
Clo=Context(prec=45,rounding=ROUND_FLOOR);Chi=Context(prec=45,rounding=ROUND_CEILING)
def sumi(A,C):
 s=D(0)
 for a in A:s=C.add(s,a)
 return s
def comp(a,b):
 x=max(D(a[0]),D(b[0]));y=min(D(a[1]),D(b[1]));assert x<=y;return x,y
def cap(tails):
 qlo=max([j+1 for j,q in enumerate(tails)if q[0]>=D('.975')],default=0)
 qhi=next((j for j,q in enumerate(tails)if q[1]<=D('.025')),len(tails))
 c95=next((j for j,q in enumerate(tails)if q[1]<=D('.05')),len(tails))
 return [qlo,qhi],c95
A,B,C,old=json.load(sys.stdin)
out=[]
for r in A:
 L,T=r['L'],r['T'];N=(L-1)**2
 q=next((x for x in B if x['L']==L and x['T']==T),None)
 prev=next((x for x in old if x['L']==L and not x['cyl']),None)
 if prev:
  p=next(y for y in prev['rows']if y['T_spin']==T)
  assert r['base_mean']==p['mean_flux_fraction'] and r['base_q95']==p['joint95_count_interval'] and r['base_tails']==p['tail_P_count_ge']
 m=tuple(map(D,r['new_mean']));tails=[tuple(map(D,x))for x in r['new_tails']]
 if q:
  m=comp(m,q['mean']);tails=[comp(a,b)for a,b in zip(tails,q['tails'])]
 m=comp(m,(Clo.divide(sumi([x[0]for x in tails],Clo),D(N)),Chi.divide(sumi([x[1]for x in tails],Chi),D(N))))
 q95,c95=cap(tails);assert q95[0]<=q95[1]
 if L==5:
  v=next(x for x in C if x['T']==T)
  comp(v['mean'],m)
  for a,b in zip(v['tails'],tails):comp(a,b)
  direct95=cap([tuple(map(D,x))for x in v['tails']])
 else:direct95=None
 width=D(r['base_mean'][1])-D(r['base_mean'][0]);newwidth=m[1]-m[0]
 assert newwidth<=width
 n=dict(L=L,T=T,base_mean=r['base_mean'],base_q95=r['base_q95'],mean=list(map(str,m)),joint95=q95,one_sided95=c95,new_tails=[list(map(str,x))for x in tails],direct95=direct95,width_fraction=str(newwidth/width))
 out.append(n)
 print(L,T,'old',list(map(float,r['base_mean'])),'new',list(map(float,m)),'joint95',r['base_q95'],'->',q95,'width_ratio',float(newwidth/width),'direct95',direct95,flush=True)
print(json.dumps(out,separators=(',',':')))
