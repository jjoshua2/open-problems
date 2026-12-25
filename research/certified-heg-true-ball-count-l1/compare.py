from fractions import Fraction as F
from math import isqrt
import json,sys
from pathlib import Path
D=json.loads(Path('anchors.json').read_text());PI=F('3.141592653589793238462643383279')
C={2:F('1106103066708001/1000000000000000'),3:F('898334428208/1000000000000')}
def atan(x,N):
 p=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(N));q=p+(-1)**N*x**(2*N+1)/(2*N+1);return min(p,q),max(p,q)
a,b=atan(F(1,5),30);c,e=atan(F(1,239),12);assert PI<16*a-4*e
def sqrtup(x):
 m=10**12;return F(isqrt(x.numerator*m*m//x.denominator)+1,m)
def ceil(x):
 m=10**12;return F(-((-x.numerator*m)//x.denominator),m)
DUP={2:4/PI,3:F(3,2)}
B=[F(j,48) for j in range(3,16)]
W={}
for d in [2,3]:
 for b in B:
  Q2=16*d*b*b
  A=2-C[d]*sqrtup(Q2)if d==2 else 3-2*C[d]*Q2
  if A<=0:continue
  Dd=DUP[d];kap=Dd*sqrtup(F(3*d))/(2*b);coef=2*Dd**(d-1)/A
  W[d,b]=(ceil(kap),ceil(coef))
def solve(d,R,delta,eps):
 vals=[]
 for (dd,b),(kap,coef)in W.items():
  if dd!=d:continue
  bias=kap/R;V=coef*delta/R**(d-1)
  l1=ceil(bias+sqrtup(V))
  # positive and negative deviation use same bound with mean-zero sharp count:
  # E[(X/m-1)_+]=E[(1-X/m)_+]=.5 E|X/m-1|
  tail=min(F(1),ceil(l1/(2*eps)));jbest=0
  for j in range(1,32):
   t=eps*F(j,32)
   bound=ceil(bias/t+V/(V+(eps-t)**2))
   if bound<tail:tail=bound;jbest=j
  vals.append((tail,l1,b,jbest))
 return min(vals),min((v[1],v[2])for v in vals)
rows=[]
for d,rlist in [(2,[x for x in D['planar']['tdl']if x['rs']in ('30','50')]+[{'rs':'infty','c':'1.106102586708'}]),(3,[r for r in D['spatial']if 'id'not in r and r['rs']in ('30','50','infty')])]:
 for r in rlist:
  delta=C[d]-F(r['c']);assert delta>=0
  for R in [20,30,50,100,200,500,1000]:
   for eps in [F(1,4),F(1,2),F(3,4),F(1)]:
    best,l1=solve(d,F(R),delta,eps)
    rows.append(dict(d=d,rs=r['rs'],pol=r.get('pol'),R=R,eps=str(eps),tail=str(best[0]),tail_b=str(best[2]),split_index=best[3],L1=str(l1[0]),L1_b=str(l1[1]),markov_upper=str(1/(1+eps))))

compar=[]
for r in rows:
 if r['eps']!='1/2' or r['R'] not in (20,30,50,100):continue
 d=r['d'];a=next(x for x in (D['planar']['tdl']+[dict(rs='infty',c='1.106102586708')]if d==2 else D['spatial'])if 'id'not in x and x['rs']==r['rs'] and x.get('pol')==r['pol'])
 delta=C[d]-F(a['c']);vals=[]
 for m in D['majorants']:
  if m['d']==d and int(m['R'])==r['R']:
   I=F(m['inflation_upper']);v=F(m['factor'])*delta;vals.append(ceil(2*(I-1+I*sqrtup(v))))
 compar.append(dict(d=d,rs=r['rs'],pol=r['pol'],R=r['R'],new_L1=r['L1'],prior_candidate_L1=str(min(vals)),strict=F(r['L1'])<min(vals)))
assert compar==json.loads(Path('comparison.json').read_text())
print('32 pending majorant candidate comparisons PASS')
