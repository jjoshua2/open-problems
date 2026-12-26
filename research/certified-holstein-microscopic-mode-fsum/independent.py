#!/usr/bin/env python3
"""Independent fixed-count phase-distance DP and exact geometry/finite variational audit."""
from fractions import Fraction as F
from decimal import Decimal,Context,ROUND_FLOOR,ROUND_CEILING
from itertools import product,combinations
from math import factorial,comb
from collections import Counter
from functools import lru_cache
import json
S=10**65
CL=Context(prec=95,rounding=ROUND_FLOOR); CU=Context(prec=95,rounding=ROUND_CEILING); CN=Context(prec=95)
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def ck(x):
 if not x:raise ArithmeticError('check failed')
class I:
 def __init__(s,x=0,y=None):
  if isinstance(x,I):s.l,s.u=x.l,x.u
  else:s.l=fl(F(x)*S);s.u=ce(F(x if y is None else y)*S)
 @classmethod
 def raw(cls,l,u):
  x=object.__new__(cls);x.l,x.u=l,u;return x
 @property
 def lo(s):return F(s.l,S)
 @property
 def hi(s):return F(s.u,S)
 def __add__(a,b):
  b=I(b);return I.raw(a.l+b.l,a.u+b.u)
 __radd__=__add__
 def __neg__(a):return I.raw(-a.u,-a.l)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);p=[x*y for x in (a.l,a.u) for y in (b.l,b.u)]
  return I.raw(min(p)//S,-(-max(p)//S))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);ck(b.l>0);p=[F(x*S,y) for x in (a.l,a.u) for y in (b.l,b.u)]
  return I.raw(fl(min(p)),ce(max(p)))
 def __rtruediv__(a,b):return I(b)/a
def dec(x,c):return c.divide(Decimal(x.numerator),Decimal(x.denominator))
def trans(x,name):
 x=I(x);ck(name!='ln' or x.l>0)
 a=CN.next_minus(getattr(CN,name)(dec(x.lo,CL)));b=CN.next_plus(getattr(CN,name)(dec(x.hi,CU)))
 return I(F(a),F(b))
def exp(x):return trans(x,'exp')
def ln(x):return trans(x,'ln')
def atan(x,n):
 a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1)
 return I(min(a,b),max(a,b))
PI=16*atan(F(1,5),55)-4*atan(F(1,239),22)

def sq(a):
 a=I(a);ck(a.l>=0)
 from math import isqrt
 return I.raw(isqrt(a.l*S),isqrt(a.u*S)+1)
# Independent 24 interval arithmetic. Use alternate Decimal brackets and interval sqrt.
from pathlib import Path
R=json.loads(Path('qmbl_holstein_momentum_fsum/prior_square.json').read_text())
P=json.loads(Path('qmbl_holstein_momentum_fsum/rows.json').read_text())['rows']
idx={(r['n'],r['T'],r['mode']):r for r in P}
count=0
for r in R:
 n,g,T=map(F,[r['n'],r['g'],r['T']]);k=F(r['atomic_upper_gap_lower']);beta=1/T
 q=exp(-beta);X2=(1+q)/(1-q)+4*g*g*n*(2-n)
 for z,w4,mode in [(2,6,'stripe'),(4,36,'checkerboard')]:
  p=idx[(r['n'],r['T'],mode)];FS=z*k
  M=16*sq(z*w4)+8*g*(z+sq(w4))*sq(X2)
  ck(F(p['F_lower'])==FS and F(p['local_X2_upper'])>=X2.hi and F(p['M3_upper'])>=M.hi)
  ck(p['strict']==(FS>0))
  if not FS:
   ck(all(F(p[x])==0 for x in ('chi_lower','structure_lower','C_magnitude_lower','Y_suppression_lower','occupation_excess_lower')))
   continue
  # using positive interval operations and direct coth and sqrt.
  chi=I(FS*FS)/M
  vspec=FS/(2*sq(M/FS))
  vm=T*chi;C0=2*g*T*chi;CC=C0;X0=4*g*g*T*chi;XX=X0;YY=I(0)
  for j in range(1,9):
   nu=2*PI*j*T;v=nu*nu;G=I(FS*FS)/(M+FS*v);D0=2/(1+v)
   if j==1:G1=G
   vm+=2*T*G
   CC+=2*g*T*D0*G
   XX+=2*g*g*T*D0*D0*G
   YY+=8*g*g*T*v*G/((1+v)*(1+v))
  excess=g*g*beta*chi*q/((1-q)*(1-q))
  checks={'chi_lower':chi.lo,'G1_lower':G1.lo,'structure_lower':max(vspec.lo,vm.lo),'structure_spectral_lower':vspec.lo,'structure_partial_matsubara_lower':vm.lo,'C_magnitude_lower':CC.lo,'C_zero_mode_lower':C0.lo,'X_enhancement_lower':XX.lo,'X_zero_mode_lower':X0.lo,'Y_suppression_lower':YY.lo,'occupation_excess_lower':excess.lo}
  for x,y in checks.items():ck(0<F(p[x])<=y)
  count+=1
ck(count==18)
print('Independent Decimal-directed all24 numeric rows all 18 x11 positive claims and6 nonwins PASS')
# Independent exact sparse integer geometry (no dense author implementation).
def add(A,B,fac=1):
 C=[dict(r) for r in A]
 for a,b in zip(C,B):
  for j,v in b.items():a[j]=a.get(j,0)+fac*v
 return [{j:v for j,v in a.items() if v} for a in C]
def mul(A,B):
 C=[]
 for a in A:
  c={}
  for j,v in a.items():
   for k,w in B[j].items():c[k]=c.get(k,0)+v*w
  C.append({k:v for k,v in c.items() if v})
 return C
def scl(A,k):return [{j:k*v for j,v in r.items() if k*v} for r in A]
def cm(A,B):return add(mul(A,B),mul(B,A),-1)
for L,qx,qy in product((6,8,10),(0,1),(0,1)):
 N=L*L;z=2*(qx+qy);w4={0:0,2:6,4:36}[z]
 coords=list(product(range(L),repeat=2));ix={p:i for i,p in enumerate(coords)}
 h=[];f=[]
 for i,(x,y) in enumerate(coords):
  h.append({ix[((x+u)%L,(y+v)%L)]:-1 for u,v in [(1,0),(-1,0),(0,1),(0,-1)]})
  f.append({i:(-1)**(qx*x+qy*y)})
 Delta=add(mul(mul(f,h),f),h,-1);A=cm(h,f)
 Fsum=cm(f,A);ck(Fsum==scl(Delta,2))
 D2=mul(Delta,Delta);D3=mul(D2,Delta);D4=mul(D2,D2)
 ck(scl(cm(A,cm(h,A)),-1)==scl(D3,2) and scl(mul(A,A),-1)==D2)
 for i in range(N):
  ck(D2[i].get(i,0)==4*z and D4[i].get(i,0)==16*w4)
 # Single-site M_i times V, trace zero and exact rank-one expression;
 # independently verify norm-vector facts at representative site, translational symmetry.
 E=[{} for _ in range(N)];E[0]={0:1}
 B=scl(cm(A,cm(E,A)),-1)
 ck(sum(b.get(i,0) for i,b in enumerate(B))==0)
 u=[a.get(0,0) for a in A]
 v=[a.get(0,0) for a in D2]
 ck(sum(a*a for a in u)==4*z and sum(a*a for a in v)==16*w4 and sum(a*b for a,b in zip(u,v))==0 and u[0]==0)
 # M_i unscaled =2 u u^T - v e^T - e v^T.
 E2=[{j:2*u[i]*u[j]-v[i]*(j==0)-(i==0)*v[j] for j in range(N) if 2*u[i]*u[j]-v[i]*(j==0)-(i==0)*v[j]} for i in range(N)]
 ck(B==E2)
print('Independent sparse 12 exact L6/L8/L10 controls: fsum, kinetic third moment, site rank-one trace zero and norm vectors PASS')
# Synthetic unequal-energy two-pole with optional degenerate weight at j0.
W=[F(1),F(2)];Delta=[F(1),F(3)];f=sum(W);m=sum(w*d*d for w,d in zip(W,Delta))
for v in map(F,[0,1,4,9,16]):
 g=sum(w/(d*d+v) for w,d in zip(W,Delta))
 ck(g>=f*f/(m+f*v))
S0=sum(w/(2*d) for w,d in zip(W,Delta));ck(S0*S0>=f**3/(4*m))
print('positive spectral Jensen and static vs dynamic controls PASS')
