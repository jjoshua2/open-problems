from fractions import Fraction as F
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path
from itertools import product
import json
# Alternate pi formula atan(1/2)+atan(1/3)=pi/4 via tangent addition;
# alternating bracket exact. Decimal.exp correctly rounded half-even, widened one adjacent Decimal on each side.
def atan(x,n):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1)for j in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,2),250);c,d=atan(F(1,3),180);PL,PH=4*(a+c),4*(b+d)
assert F(314159,100000)<PL<PH<F(314160,100000)
def ex(x):
 with localcontext()as c:
  c.prec=140;c.rounding=ROUND_FLOOR
  dL=Decimal(x.numerator)/Decimal(x.denominator)
  c.rounding=ROUND_CEILING
  dU=Decimal(x.numerator)/Decimal(x.denominator)
  return F(dL.exp().next_minus()),F(dU.exp().next_plus())
def gauss(xlo,xhi):return ex(-xhi)[0],ex(-xlo)[1]
# Independent larger cut. For integer m>=M+1, e^(-a m²)<=first rho^j; weight m² exact sums.
def tails(a,s=F(0),M=16):
 m=M+1+s;_,r=ex(-a*(2*m+1));_,f=ex(-a*m*m);assert r<1
 return f/(1-r),f*(m*m/(1-r)+2*m*r/(1-r)**2+r*(1+r)/(1-r)**3)
A=json.loads(Path('rows.json').read_text());ans={}
for row in A['unique_y']:
 y=F(row['y']);p=PL*PL*y;q=PH*PH*y
 ll,hh,mm,nn=F(0),F(0),F(0),F(0)
 for j in range(1,17):
  l,h=gauss(p*j*j,q*j*j);ll+=l;hh+=h;mm+=j*j*l;nn+=j*j*h
 t,w=tails(p);hh+=t;nn+=w
 if row['status']=='denominator_nonwin':assert ll>=F(1,2);print(y,'positive denominator fails even exact R lower');continue
 assert hh<F(1,2)
 cur=4*PH*PH*y*nn/(1-2*hh);flux=4*hh/(1-4*hh*hh);ratio=(1+2*hh)/(1-2*hh)
 assert cur<=F(row['cap']) and flux<=F(row['flux_cap']) and ratio<=F(row['ratio_cap'])
 assert (F(row['cap'])<1)==(row['status']=='material')
 ans[y]=(cur,flux,ratio)
 print(y,row['status'],'alternate tight cap',float(cur),float(flux))
for y in sorted(set(F(r['y'])for r in A['direct_controls'])):
 zz=[]
 for row in A['direct_controls']:
  if F(row['y'])!=y:continue
  s=F(row['residue_fraction']);a=1/y;zl=zh=ml=mh=F(0)
  for j in range(-40,41):
   x=(F(j)+s)**2;l,h=ex(-a*x);zl+=l;zh+=h;ml+=x*l;mh+=x*h
  for sg in [-1,1]:
   t,w=tails(a,sg*s,M=40);zh+=t;mh+=w
  cl=1-2*a*mh/zl;ch=1-2*a*ml/zh
  assert F(row['lo'])<=cl<=ch<=F(row['hi']) and F(row['Zlo'])<=zl<=zh<=F(row['Zhi'])
  if s==0:assert cl>0
  if s==F(1,2):assert ch<0
  zz.append((zl,zh));print('direct',str(y),str(s),float(cl),float(ch),'PASS')
 assert max(h for l,h in zz)/min(l for l,h in zz)<=ans[y][2]
r=F(1,10000)
assert ex(-PL*PL)[1]<r and 4*PH*PH*(1+r)/((1-r)**2*(1-3*r))<40
assert 4/(1-r)/(1-(2*r/(1-r))**2)<5
assert F(1,3)>1/(PL*PL)
print('alternate all14 points, all16 direct controls and4 partition ratio controls, continuous y>=1/3 and y>=1 analytic constants PASS')
