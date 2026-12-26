from fractions import Fraction as F
from math import factorial
import json,sys
a=json.loads(sys.argv[1]);b=json.loads(sys.argv[2]);assert sum(F(7,10)**j/factorial(j)for j in range(5))>2;assert sum(F(11,10)**j/factorial(j)for j in range(6))>3
def ceil(x):return F((x*10**12).__ceil__(),10**12)
def rootceil(A,B,C):
 # root x^2 - A*B*x -A*C <=0, positive root; exact rational integer grid
 lo=0;hi=10**12
 while lo<hi:
  m=(lo+hi)//2;x=F(m,10**12)
  if x*x-A*B*x-A*C>=0:hi=m
  else:lo=m+1
 return F(lo,10**12)
for d,rows,U,t,L,m,ent in [(2,a,F('-.4886423'),F(8,5),F('-3.218345'),F('.943833'),F('.7')),(3,b,F('-1.462948907'),F(23,4),F('-10.79515'),F('.983'),F('1.1'))]:
 b0=(4*U-L)/(2*t);G=m*m/4;assert b0*b0<G
 pair=(4*U-F('-7.381460'))/(4*F(13,2))if d==2 else None
 n=0
 for row in rows:
  T=F(row[0]);e=ent*T;A=b0+2*e/t;C=2*G*e/t
  old=min(G,pair+e/F(13,2))if d==2 else G
  best=min(ceil(old),rootceil(A,b0,C));strict=old*old-A*b0*old-A*C>0
  assert best==F(row[1]) and strict==row[-1],(d,T,best,row)
  if d==2:assert ceil(old)==F(row[2])
  n+=strict
 print(d,'ground',b0*b0,'geometry',G,'pair',pair,'all rows',len(rows),'strict',n)
