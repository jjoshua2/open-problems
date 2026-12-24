"""Exact moment normalization for multi-mode e=f continuum witness."""
from fractions import Fraction as Q
from math import isqrt
import gzip,json
D=json.load(gzip.open('witness_rational.json.gz','rt'))
F=D['F'];sh=D['shells'];unit=Q(D['unit']);den=D['scale_den']
def atan(q,m):
 s=sum(((-1)**i*Q(1,q**(2*i+1)*(2*i+1)) for i in range(m)),Q());t=s+(-1)**m*Q(1,q**(2*m+1)*(2*m+1));return min(s,t),max(s,t)
a,b=atan(5,40);c,d=atan(239,16);pl,ph=16*a-4*d,16*b-4*c
def integral_integer(v):
 S=0
 for A,B,u,w in zip(sh,sh[1:],v,v[1:]):
  delta=B-A
  moments=[60*A*A//(p+1)+120*A*delta//(p+2)+60*delta*delta//(p+3) for p in range(3)]
  m0,m1,m2=moments
  S+=delta*((m0-2*m1+m2)*u*u+2*(m1-m2)*u*w+m2*w*w)
 return S
factor_hi=unit**3/(2*pl**2*60*den**2)
norm_hi=[2*factor_hi*sum(integral_integer(row) for row in F[0][i]) for i in range(3)]
scales=[]
for n in norm_hi:
 Dn=10**12;x=Q(1)/n*Q(999999999,1000000000)
 s=Q(isqrt(x.numerator*Dn*Dn//x.denominator),Dn)
 assert s*s*n<1
 scales.append(s)
CH_hi=factor_hi*sum(integral_integer(row) for mode in F[2] for row in mode)
print('exact continuum row norm uppers',[float(n*s*s) for n,s in zip(norm_hi,scales)],'CH upper',float(CH_hi),'scales',list(map(str,scales)),flush=True)
