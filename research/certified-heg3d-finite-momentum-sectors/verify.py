from itertools import product,combinations_with_replacement,permutations
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json
C=F('0.898334805074170')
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
def coeff(N):
 l=root(4*pl*N/3,3)[0];h=root(4*ph*N/3,3)[1]
 return 2*pl*pl/(N*h*h),2*ph*ph/(N*l*l),h
# Prior independently verified conservative N14 HF source (closed-shell ex=51/2, xi<-11/4).
n14=coeff(14)
# xi upper strict via Gaussian tail as in original spin calibration.
from math import factorial
q=F(1,20);assert sum(pl**i/factorial(i)for i in range(16))>20 and 2/pl*((1+2*q/(1-q**3))**3-1)<F(1,4)
hf_c=F('2.837297479')/(2*n14[2])+F(51,2)/(14*ph*n14[2])
def ceil(x):return -((-x.numerator)//x.denominator)
def parityceil(x,p):
 a=ceil(x);return a+(a-p)%2
def tangents(N):
 V=[p for p in product(range(-4,5),repeat=3)]
 out=[]
 for t in combinations_with_replacement(range(9),3):
  m=tuple(reversed(t));a=sorted(8*sum(x*x for x in p)-sum(x*y for x,y in zip(m,p))for p in V)
  assert a[N//2-1]<160
  out.append((m,2*sum(a[:N//2])))
 T0=next(x for m,x in out if m==(0,0,0))//8
 # Free reference is closed shell for all chosen populations, exact uniqueness at min kinetic.
 v=sorted(sum(x*x for x in p)for p in V);assert v[N//2-1]<v[N//2]
 assert 2*sum(v[:N//2])==T0
 # Pack exact tangent+integral parity in sorted momentum representatives.
 rows=[]
 for p in combinations_with_replacement(range(N//2+1),3):
  p=tuple(reversed(p));mmax=max(b+sum(x*y for x,y in zip(m,p))for m,b in out)
  a=parityceil(F(mmax,8),sum(p)%2)
  if any(p):a=max(a,parityceil(F(T0+1),sum(p)%2))
  # generic continuous momentum inequality T>=|P|²/N and closed shell+parity.
  old=parityceil(F(sum(x*x for x in p),N),sum(p)%2)
  old=max(old,parityceil(F(T0+int(any(p))),sum(p)%2))
  count=len(set(permutations(p)))*2**sum(x!=0 for x in p)
  rows.append((p,a,old,count))
 assert sum(n for p,a,o,n in rows)==(N+1)**3
 return T0,rows
A=json.loads(Path('inputs.json').read_text())
out=[];caches={}
for r in A:
 N=r['N'];rs=F(r['rs']);assert r['sha']==r['live'] and r['params']['N_up']==r['params']['N_dn']==N//2 and F(str(r['params']['rs']))==rs and r['params']['twist']=='Gamma';co,hi,h=coeff(N);tc=co/rs**2
 if N not in caches:caches[N]=tangents(N)
 T0,rows=caches[N]
 U=F(r['U'])if 'U'in r else hi*T0/rs**2-hf_c/rs
 budget=(U+C/rs)/tc;assert budget>=T0;K=budget.numerator//budget.denominator
 actual=[(p,t,n)for p,t,o,n in rows if t<=K];old=[(p,o,n)for p,t,o,n in rows if o<=K]
 allowed=sum(n for p,t,n in actual);prev=sum(n for p,t,n in old);assert 0<allowed<=prev
 maxP=max(sum(x*x for x in p)for p,t,n in actual);oldP=max(sum(x*x for x in p)for p,t,n in old)
 tmin_nonzero=min(t for p,t,o,n in rows if any(p))
 gap=tc*tmin_nonzero-C/rs-U
 out.append(dict(id=r['id'],N=N,rs=str(rs),T0=T0,total_kinetic_budget=K,boost_count=(N+1)**3,old_count=prev,new_count=allowed,maxP2=maxP,oldmaxP2=oldP,P0_only=allowed==1,nonzero_gap_lower=str(gap),allowed_shape_count=len(actual),oldshape_count=len(old)))
 print(r['id'],'T0',T0,'budget',K,'old/new',prev,allowed,'max P2',oldP,maxP,'P0 only',allowed==1,flush=True)
assert out==json.loads(Path('rows.json').read_text())
assert len(out)==23 and sum(r['new_count']<r['old_count']for r in out)==14 and sum(r['P0_only']for r in out)==2
print('all23 exact endpoint rows PASS,14 tangent gains,2 P0,7 nonwins')
