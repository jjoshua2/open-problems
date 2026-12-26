from fractions import Fraction as F
from math import factorial,comb
from itertools import product
from functools import lru_cache
from pathlib import Path
import json
S=10**90
def up(x): return F(-((-x.numerator*S)//x.denominator),S)
def lo(x): return F(x.numerator*S//x.denominator,S)
def exp_pair(x):
 assert x>=0
 t=0
 while x>1:
  x/=2;t+=1
 s=sum(x**j/factorial(j) for j in range(101))
 tail=x**101/factorial(101)/(1-x/102)
 a,b=lo(s),up(s+tail)
 for i in range(t):a,b=lo(a*a),up(b*b)
 return a,b
def exp_upper(x):
 if x>=0:return exp_pair(x)[1]
 return up(1/exp_pair(-x)[0])
def atan(q,n):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(n));t=s+(-1)**n*q**(2*n+1)/(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,5),40);c,d=atan(F(1,239),20);pl,ph=16*a-4*d,16*b-4*c
def root(x,n):
 s=10**20;l,h=0,s
 while F(h,s)**n<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,s)**n<=x:l=m
  else:h=m
 return F(l,s),F(h,s)
def gaussian_tail(x,m):
 # x upper base e^-b; m first positive integer, gap>=2m+1
 q=up(x**(2*m+1));w=up(x**(m*m));assert q<1
 return up(w/(1-q)),up(w*(m*m/(1-q)+2*m*q/(1-q)**2+q*(1+q)/(1-q)**3))
def bound(y):
 assert y>0
 x=exp_upper(-pl*pl*y)
 s=up(sum(up(x**(m*m))for m in range(1,5)))
 u=up(sum(m*m*up(x**(m*m))for m in range(1,5)))
 r,t=gaussian_tail(x,5);s=up(s+r);u=up(u+t)
 if 1-2*s<=0:return None,None,None
 R=up((1+2*s)/(1-2*s));flux=up(4*s/(1-4*s*s))
 return up(4*ph*ph*y*u/(1-2*s)),flux,R
def expm(a):
 if a==0:return F(1),F(1)
 l,h=exp_pair(a);return lo(1/h),up(1/l)
def direct(y,s):
 a=1/y;M=32;zl=zh=ml=mh=F(0)
 for q in range(-M,M+1):
  u=(q+s)**2;l,h=expm(a*u)
  zl+=l;zh+=h;ml+=u*l;mh+=u*h
 for sign in (-1,1):
  u=F(M+1)+sign*s;v=exp_upper(-a*(2*u+1));w=exp_upper(-a*u*u);assert v<1
  zh+=up(w/(1-v));mh+=up(w*(u*u/(1-v)+2*u*v/(1-v)**2+v*(1+v)/(1-v)**3))
 assert zl>0
 return lo(1-2*a*mh/zl),up(1-2*a*ml/zh),zl,zh
r0=F(1,10000);assert exp_upper(-pl*pl)<r0 and 4*ph*ph*(1+r0)/((1-r0)**2*(1-3*r0))<40
assert 4/(1-r0)/(1-(2*r0/(1-r0))**2)<5
print('analytic 40*y*exp(-pi^2*y) curvature and 5*exp(-pi^2*y) flux envelope for y>=1 PASS',flush=True)
Y=[F(t)for t in ('0.05','0.1','0.15','0.2','0.25','1/3','0.5','0.75','1','1.5','2','3','4','8')]
rows=[]
for y in Y:
 b,f,R=bound(y)
 rows.append(dict(y=str(y),status='denominator_nonwin'if b is None else 'material'if b<1 else 'nonmaterial',cap=None if b is None else str(b),flux_cap=None if f is None else str(f),ratio_cap=None if R is None else str(R)))
 print(y,None if b is None else float(b),None if f is None else float(f),flush=True)
cross=[]
for y in map(F,('0.5','1','2','4')):
 b,f,R=bound(y); zz=[]
 for s in [F(0),F(1,14),F(1,4),F(1,2)]:
  l,h,zl,zh=direct(y,s);assert -b<=l<=h<=b;zz.append((zl,zh))
  if s==0:assert l>0
  if s==F(1,2):assert h<0
  cross.append(dict(y=str(y),residue_fraction=str(s),lo=str(l),hi=str(h),Zlo=str(zl),Zhi=str(zh)))
  print('direct',y,s,float(l),float(h),flush=True)
 assert max(t[1]for t in zz)/min(t[0]for t in zz)<=R
 print('direct full twist ratio controls PASS',y,flush=True)
assert len(rows)==14 and len(cross)==16
A=json.loads(Path('inputs.json').read_text());Ns=sorted(set(a['N']for a in A));assert Ns==[14,38,54,66,114] and len(A)==23
for r in A:assert r['sha']==r['live'] and r['params']['twist']=='Gamma'
out=dict(unique_y=rows,direct_controls=cross,actual_N=Ns)
if Path('rows.json').exists():assert out==json.loads(Path('rows.json').read_text())
print('all14 universal points and16 direct sign/enclosure controls PASS')
print('ROWS='+json.dumps(out,separators=(',',':')))
