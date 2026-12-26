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
def C6(j):return comb(6,j)if 0<=j<=6 else 0
V=[sum(k*k for k in p)for p in product(range(-4,5),repeat=3)]
assert V.count(0)==1 and V.count(1)==6 and V.count(2)==12
from collections import Counter
M=Counter(v for v in V if v>=2)
@lru_cache(None)
def Z(a):
 x=exp_upper(-a);assert 0<x<1
 pw={v:up(x**v) for v in range(49)}
 th=up(1+2*sum(pw[j*j]for j in range(1,5))+2*pw[25]/(1-pw[11]))
 assert 1-pw[11]>0
 tail=up(6*pw[24]*th*th/(1-pw[11]))
 P=[F(1)]+[F(0)]*7
 for v,n in M.items():
  w=pw[v-1]
  for j in range(7,0,-1):
   P[j]=up(sum(P[j-k]*comb(n,k)*w**k for k in range(min(n,j)+1)))
 for j in range(7,0,-1):
  P[j]=up(sum(P[j-k]*tail**k/factorial(k) for k in range(j+1)))
 E=up(sum(P[j]*(C6(j)+x*C6(j-1))for j in range(1,8)))
 assert E>=0
 return E
def prob(a):return up(a/(1+a))
def fceil(x,d=12):return str(-((-x.numerator*10**d)//x.denominator))
tau=[F(t)for t in ('0.01','0.02','0.025','0.04','0.05','0.075','0.1','0.125','0.15','0.2','0.25','0.5','1')]
A=json.loads(Path('inputs.json').read_text())
rows=[]
for r in A:
 if r['N']!=14:continue
 rs=F(r['rs'])
 assert r['sha']==r['live'] and r['params']=={'N_up':7,'N_dn':7,'rs':float(rs),'twist':'Gamma'}
 for t in tau:
  a=1/t
  if D*rs>=1:
   # Proof of nonwin: the direct majorant expression is at least 144 exp(a*(D rs-1)).
   # D is our fixed certified upper coefficient, not the true unknown slack.
   rows.append(dict(id=r['id'],tau=str(t),status='analytic_nonwin',certificate_expression_lower='144',cap='1'))
   continue
  E=Z(a);fac=exp_upper(a*D*rs)
  raw=up(fac*(2*E+E*E));p=prob(raw)
  sep=[]
  for j in range(1,8):
   rho=F(j,8);e=Z(a*rho)
   Asep=up(exp_upper(a*(D*rs-1+rho))*(1+e)**2)
   sep.append((prob(Asep),rho))
  old,rho=min(sep)
  rows.append(dict(id=r['id'],tau=str(t),status='strict_half' if p<F(1,2) else 'finite_nonmaterial',cap_numerator_1e12=fceil(p),cap_numerator_1e40=fceil(p,40),split_numerator_1e12=fceil(old),split_numerator_1e40=fceil(old,40),best_split_rho=str(rho),better_than_split=p<old))
  print(r['id'],str(t),f'cap={float(p):.12g} split={float(old):.12g}')
print('rows',len(rows),'half',sum(r['status']=='strict_half' for r in rows),'analytic_nonwin',sum(r['status']=='analytic_nonwin' for r in rows),'better_split',sum(r.get('better_than_split',False)for r in rows))
assert len(rows)==208 and sum(r['status']=='strict_half' for r in rows)==10 and sum(r['status']=='analytic_nonwin' for r in rows)==182 and sum(r.get('better_than_split',False) for r in rows)==26
if Path('rows.json').exists(): assert rows==json.loads(Path('rows.json').read_text())
print('ROWS='+json.dumps(rows,separators=(',',':')))
