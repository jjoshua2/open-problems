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
N=14;C=F('0.898334805074170')
l=root(4*pl*N/3,3)[0];h=root(4*ph*N/3,3)[1]
co=2*pl*pl/(N*h*h)
hf=F('2.837297479')/(2*h)+F(51,2)/(N*ph*h)
D=up((C-hf)/co)
assert F('4.11046')<D<F('4.11048')
from collections import Counter
from itertools import product
V=[p for p in product(range(-4,5),repeat=3)]
assert sum(sum(z*z for z in p)==1 for p in V)==6
def pair_insert(P,Q,w,m):
 # exact positive update, input Q weights squared sum of pair momenta, signs cancel
 for j in range(7,0,-1):
  p,q=P[j],Q[j]
  p+=2*w*P[j-1]
  q+=2*w*Q[j-1]+2*w*m*m*P[j-1]
  if j>=2:p+=w*w*P[j-2];q+=w*w*Q[j-2]
  P[j]=up(p);Q[j]=up(q)
def arrays():
 return [F(1)]+[F(0)]*7,[F(0)]*8
@lru_cache(None)
def ZM(a):
 x=exp_upper(-a);assert 0<x<1
 pw={v:up(x**v) for v in range(49)}
 th=up(1+2*sum(pw[j*j]for j in range(1,5))+2*pw[25]/(1-pw[11]))
 v=pw[11];assert v<1
 G=25/(1-v)+10*v/(1-v)**2+v*(1+v)/(1-v)**3
 T0=up(pw[24]/(1-v));T2=up(pw[24]*G)
 M2=up(2*(sum(j*j*pw[j*j]for j in range(1,5))+pw[25]*G))
 tail=up(6*T0*th*th)
 moment=up(2*T2*th*th+4*T0*M2*th)
 P,Q=arrays()
 # group equal energy and momentum-component-squared weights after exact +/- pairing
 m=Counter()
 for p in V:
  if p<=tuple(-x for x in p):continue
  v=sum(x*x for x in p)
  if v>=2:m[(v,p[0]*p[0])]+=1
 assert sum(m.values())==(729-7)//2
 for (v,sq),n in m.items():
  # repeated identical positive blocks, use square root integer-free moment coefficient directly
  w=pw[v-1]
  for i in range(n):
   for j in range(7,0,-1):
    p,q=P[j],Q[j]
    p+=2*w*P[j-1];q+=2*w*Q[j-1]+2*w*sq*P[j-1]
    if j>=2:p+=w*w*P[j-2];q+=w*w*Q[j-2]
    P[j]=up(p);Q[j]=up(q)
 # exact total positive convolution with tail bounds
 P0,Q0=P[:],Q[:]
 B=[up(tail**j/factorial(j))for j in range(8)]
 C=[F(0)]+[up(j*moment*tail**(j-1)/factorial(j-1))for j in range(1,8)]
 for j in range(8):
  P[j]=up(sum(P0[j-i]*B[i]for i in range(j+1)))
  Q[j]=up(sum(Q0[j-i]*B[i]+P0[j-i]*C[i]for i in range(j+1)))
 H,J=arrays()
 for i in range(3):pair_insert(H,J,F(1),int(i==0))
 for j in range(7,0,-1):H[j]=up(H[j]+x*H[j-1]);J[j]=up(J[j]+x*J[j-1])
 E=up(sum(H[j]*P[j]for j in range(1,8)))
 M=up(sum(H[j]*Q[j]+J[j]*P[j]for j in range(1,8)))
 return 1+E,M
tau=[F(t)for t in ('0.01','0.02','0.025','0.04','0.05','0.075','0.1','0.125','0.15','0.2','0.25','0.5','1')]
A=json.loads(Path('inputs.json').read_text())
old=json.loads(Path('prior_thermal_rows.json').read_text());oldmap={(r['id'],F(r['tau'])):r for r in old}
# Literal first excitation coordinate moment (both species) exactly 144.
holes=[p for p in V if sum(x*x for x in p)==1];parts=[p for p in V if sum(x*x for x in p)==2]
assert len(holes)==6 and len(parts)==12 and 2*sum((p[0]-h[0])**2 for p in parts for h in holes)==144
rows=[]
for r in A:
 if r['N']!=14:continue
 rs=F(r['rs'])
 for t in tau:
  if D*rs>=1:
   assert 2*144/(14*t)>1
   rows.append(dict(id=r['id'],tau=str(t),status='analytic_nonwin',curvature_lb='no_positive_bound'))
   continue
  Z,M=ZM(1/t)
  Vup=up(exp_upper(D*rs/t)*2*Z*M)
  curv=lo(1-2*Vup/(14*t))
  op=F(int(oldmap[r['id'],t]['cap_numerator_1e40']),10**40)
  x=exp_upper(-1/t);v=up(x*x)
  # Galilean conditional tail moment: geometric series for 2 N^2 sum_{m>=1}(m+1/2)^2 x^{2m}.
  tail=up(2*14**2*(v*(1+v)/(1-v)**3+v/(1-v)**2+v/(4*(1-v))))
  coarse=up(49*op+tail);coarsecurv=lo(1-2*coarse/(14*t))
  rows.append(dict(id=r['id'],tau=str(t),status='positive' if curv>0 else 'nonwin',variance_upper=str(Vup),normalized_curvature_lower=str(curv),coarse_variance_upper=str(coarse),coarse_curvature_lower=str(coarsecurv),moment_strict=Vup<coarse,coarse_positive=coarsecurv>0))
  print(rs,t,float(Vup),float(curv))
assert len(rows)==208 and sum(r['status']=='positive' for r in rows)==10
if Path('rows.json').exists():assert rows==json.loads(Path('rows.json').read_text())
print('rows',len(rows),'positive',sum(r['status']=='positive' for r in rows),'coarse positive',sum(r.get('coarse_positive',False)for r in rows),'direct moment gains',sum(r.get('moment_strict',False)for r in rows))
print('ROWS='+json.dumps(rows,separators=(',',':')))
