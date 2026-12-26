from fractions import Fraction as F
from math import factorial
from functools import lru_cache
from pathlib import Path
import json
S=10**140
def up(x):return F(-((-x.numerator*S)//x.denominator),S)
def lo(x):return F(x.numerator*S//x.denominator,S)
def expneg(a):
 assert a>0
 n=0
 while a>1:a/=2;n+=1
 s=sum(a**j/factorial(j)for j in range(121))
 u=s+a**121/factorial(121)/(1-a/122)
 l,h=lo(1/u),up(1/s)
 for _ in range(n):l,h=lo(l*l),up(h*h)
 assert 0<=l<=h<1
 return l,h
def power(x,n,round):
 assert n>=0
 y=F(1)
 while n:
  if n&1:y=round(y*x)
  n//=2
  if n:x=round(x*x)
 return y
@lru_cache(None)
def calc(N,t,k):
 assert N%2==0 and N>=2 and k in (0,1)
 xl,xh=expneg(1/t)
 assert xl>0
 @lru_cache(None)
 def p(e):
  assert e>=0
  return power(xl,e,lo),power(xh,e,up)
 M=8
 assert M>k+1
 vals=[]
 for r in range(N//2+1):
  I=F(0);O=F(0)
  Olo=F(0);Ihi=F(0)
  for q in range(-M,M+1):
   e=N*q*q+2*r*q
   assert e>=0
   a,b=p(e)
   if abs(r+N*q)<=N//2+k*N:I+=a;Ihi+=b
   else:O+=b;Olo+=a
  # Both monotone q tails, first omitted m=M+1. Increment for m>=M+1.
  m=M+1
  for sign in (-1,1):
   e=N*m*m+sign*2*r*m
   gap=N*(2*m+1)+sign*2*r
   assert e>0 and gap>0
   a,b=p(e);_,v=p(gap)
   assert v<1
   O=up(O+b/(1-v))
  assert I>=1
  low=lo(Olo/(Ihi+Olo));high=up(O/(I+O))
  vals.append((low,high,r))
 # Uniform sharp residue formula for k=0, including boundary double tie.
 # For all k evaluate complete residue enumeration, so no monotonicity assumption.
 _,v,r=max(vals,key=lambda z:z[1])
 if k==0:
  a,b,rr=vals[N//2-1]
  # Upper/lower rounded residue ordering can be ambiguous for astronomically small tails;
  # require analytic worst formula envelope independent of numerical argmax.
  assert all(z[1]<=b+F(1,10**125)for z in vals)
  v=b
  r=rr
 # exact 3-coordinate product, conditional factorization
 high=up(1-(1-v)**3)
 # elementary global comparator at k0: S<=2 x^2/(1-x^2)
 # for k1 same sum starts at m=2, E>=2m
 q=power(xh,2,up);g=up(2*power(q,k+1,up)/(1-q))
 crude=up(1-F(1,1+g)**3)
 return min(high,crude),crude,r
A=json.loads(Path('inputs.json').read_text())
T=[F(t)for t in ('0.01','0.025','0.05','0.1','0.2','0.5','1','2','4','8','16','32')]
out=[]
def ceil40(p):return str(-((-p.numerator*10**130)//p.denominator))
for a in A:
 N=a['N'];assert N%2==0 and a['params']['twist']=='Gamma' and a['params']['N_up']+a['params']['N_dn']==N and a['sha']==a['live']
for N in sorted(set(a['N']for a in A)):
 for t in T:
  for k in (0,1):
   p,c,r=calc(N,t,k)
   out.append(dict(N=N,tau=str(t),k=k,event_threshold=N//2+k*N,cap_numerator_1e130=ceil40(p),crude_numerator_1e130=ceil40(c),selected_residue=r,strict_crude=int(ceil40(p))<int(ceil40(c)),material=p<F(1,2)))
assert len(out)==120
if Path('rows.json').exists():assert out==json.loads(Path('rows.json').read_text())
for N in sorted(set(a['N']for a in A)):
 for t in T:
  p0,_,r0=calc(N,t,0);p1,_,r1=calc(N,t,1)
  print(N,str(t),f'{float(p0):.12g}',f'{float(p1):.12g}',r0,r1)
print('all',len(out),'rows; strict crude',sum(x['strict_crude']for x in out),'material',sum(x['material']for x in out),flush=True)
print('ROWS='+json.dumps(out,separators=(',',':')))
