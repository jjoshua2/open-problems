import json,sys
from fractions import Fraction as F
from mpmath import iv
from collections import Counter
iv.dps=80
d=json.loads(sys.argv[1]);rows=json.loads(d['rows.json']);prior=json.loads(d['orientation_cert.json']);reg=json.loads(d['registry_rows.json'])
def ivf(x): return iv.mpf(x.numerator)/x.denominator
def exact(x):
 s,m,e,b=x._mpi_[0];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def ceil(x): return -((-x.numerator*10**12)//x.denominator)/F(10**12)
def floor(x):return F(x.numerator*10**12//x.denominator,10**12)
for row,old in zip(rows,[F('-1.006235891748'),F('-2.814700371020')]):
 r=next(x for x in reg if x['id']==row['id']);q=next(x for x in prior if x['R']==r['R'])
 R=F(q['R']);gap=F(q['G']);p=F(q['mean'][0]);C=F(q['variance_upper']);D=F(q['distance_upper']);base=2*F(q['h0'])+F(q['Za']*q['Zb'],R);U=F(row['U'])
 assert gap>0 and C>=0 and 0<=D<=1 and p>=0
 singles=[];groups={}
 for cen,ty,x,y,w in q['features']:
  x,y,w=map(F,(x,y,w));assert abs(x)==abs(y) and x>0 and w>0 and ((cen=='A' and y==x) or (cen=='B' and y==-x))
  if ty=='one':singles.append(w)
  else:groups.setdefault((cen,x,y,w),[]).append(ty)
 assert all(Counter(g)==Counter(['r','z','xy']) for g in groups.values())
 scalar=sum(singles);assert scalar==F(q['T0'])
 W=ivf(scalar)+iv.exp(-2)*ivf(sum(2*w/(2*x/R)**2 for (_,x,y,w) in groups))
 wmax=F(row['Wmax']);assert W<ivf(wmax) and W>ivf(wmax-F(1,10**12))
 def LB(t):
  if t==0:return base
  # exact PSD feasibility via determinant, no square root
  # lower y = base + s - gap*D, so s = y-base+gap*D
  def ok(y):
   if y<=base:return True
   s=y-base+gap*D
   return t*p>=s and gap>=s and (t*p-s)*(gap-s)>=t*t*C
  l=-10*10**12;h=10*10**12
  while h-l>1:
   m=(h+l)//2
   if ok(F(m,10**12)):l=m
   else:h=m
  return F(l,10**12)
 assert LB(F(1))==F(r['lower_total'])
 for z in row['rows']:
  a=F(z['radius']); candidates=[]
  for j in range(33):
   t=F(j,32);den=1/a-t*wmax
   if den>0:
    l=LB(t);assert l<=U
    candidates.append((min(F(1),ceil((U-l)/den)),t,l))
  c,t,l=min(candidates)
  assert (c,t,l)==tuple(F(z[k]) for k in ['upper','theta','Htheta_lower'])
  assert F(z['same_trial_bare_upper'])==min(F(1),ceil(a*(U-base)))
  assert F(z['old_product_bare_upper'])==min(F(1),ceil(a*(old-base)))
 print(row['id'],'all 7 cap rows, PSD binary search and grouped angular weights PASS')
