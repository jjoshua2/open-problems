from fractions import Fraction as F
from math import comb
import json,sys
from mpmath import iv
iv.dps=60
rows=json.loads(sys.argv[1])
L={F('.01'):F(-125143,161280),F('.1'):F(-439,576),F(1):F(-1898387,2700000),F(10):F(-9018767,21600000)}
def up(x):return F((x*10**12).__ceil__(),10**12)
def v(x):x=F(x);return iv.mpf(x.numerator)/x.denominator
def hi(x):
 s,m,e,b=x._mpi_[1];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
c=[2,1,-1,-2,-1,1]
eq=[(-c[x]-c[y])**2 for x in range(6) for y in range(6) if (x,y)<((x+3)%6,(y+3)%6)]
assert len(eq)==18 and sum(sorted(eq,reverse=True)[:13])==72
print('bipartite squared singular spectrum',sorted(eq,reverse=True))
def cap(l,e):
 assert l<=e
 if e>=0:return F(1)
 def excludes(p):
  r=l*(1-p)-e
  return r>0 and r*r>288*p*(1-p)
 assert excludes(F(1))
 lo=0;hi=10**12
 while lo<hi:
  m=(lo+hi)//2
  if excludes(F(m,10**12)):hi=m
  else:lo=m+1
 return F(lo,10**12)
# Full canonical thermal rank bound with uniform occupation trace.
rank=2*comb(18,13);dim=comb(36,13)
def rankcap(V,T,L):
 mean=F(72*13*12,36*35)*V
 return min(F(1),up(hi(v(F(rank,dim))*iv.exp(v((mean-L)/T)))))
out=[]
for r in rows:
 V,T=F(r['V']),F(r['T']);l=36*L[V];e=36*F(r['Eupper'])
 p=cap(l,e);q=rankcap(V,T,l) if T else F(1)
 out.append({'V':str(V),'T':str(T),'compression':str(p),'rank':str(q),'selected':str(min(p,q))})
for V in L:
 for T in map(F,['1','2','4','8','16','32']):
  q=rankcap(V,T,36*L[V]);out.append({'V':str(V),'T':str(T),'compression':None,'rank':str(q),'selected':str(q)})
print('ROWS',json.dumps(out,separators=(',',':')))
