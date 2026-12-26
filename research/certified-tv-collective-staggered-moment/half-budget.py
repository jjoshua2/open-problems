from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json,sys
from mpmath import iv
iv.dps=65;N=64;rho=F(1,2);d=0
def up(x,s=10**12):return F((x*s).__ceil__(),s)
def ep(x):
 s,m,e,b=x._mpi_[1];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def v(x):x=F(x);return iv.mpf(x.numerator)/x.denominator
@lru_cache(None)
def neglog(x):return up(ep(-iv.ln(v(x))),10**16)
S=up(ep(iv.ln(iv.mpf(comb(N,N//2)))/N),10**16)
L={F(0):-F(28+16*F(14142135623730950489,10**19),64),F(1):F(-1217748933174571772731,2400000000000000000000),F(2):F(-91807,300000),F(4):F(-849311,4800000)}
U={F(1):F(-46031047701,100000000000),F(2):F(-145573223,500000000),F(4):F(-4003314469,25000000000)}
def Cinterval(V,E):
 l=F(0);h=F(1)
 for J,B in L.items():
  if J>V:l=max(l,(B-E)/(J-V))
  elif J<V:h=min(h,(E-B)/(V-J))
 assert l<=h
 return l,h
def matching(V,E):
 l,h=Cinterval(V,E);best=S
 points=[l,h]
 if l<E/V<h:points.append(E/V)
 for i in range(7):
  C=min(F(1)-F(1,10000),max(F(1,10000),l+(h-l)*F(i,6)));b=rho-C/2
  for f in map(F,['0','.25','.5','.75','.9','.97']):
   z=f*b;q=(C/2,C/2,b+z,b-z);a,b0,c,e=map(neglog,q);assert min(q)>0 and sum(q)==1 and c<=e
   vals=[((a+b0)*x/2+(c+e)*(rho-x/2)+(c-e)*max(F(0),(V*x-E)/4))/2 for x in points]
   best=min(best,max(vals))
 return best
out=[]
for V in U:
 for T in map(F,['0','.01','.025','.05','.1','.15','.2','.3','.5','1','2','4','6','7','8','12','16','24']):
  E=U[V]+T*S;l0,h0=Cinterval(V,E);E0=E
  if T:
   for _ in range(5):E=min(E,U[V]+T*matching(V,E))
  l,h=Cinterval(V,E);assert l>=l0 and h<=h0
  e=up(E);cl=F((l*10**12).__floor__(),10**12);D=64*(e-V*cl)-64*L[F(0)]
  assert D>=0
  out.append({'V':str(V),'T':str(T),'Eupper':str(e),'Cmin':str(cl),'Kdeficit':str(D),'dimension_Eupper':str(up(E0)),'dimension_Cmin':str(F((l0*10**12).__floor__(),10**12))})
print(json.dumps(out,separators=(',',':')))
