from fractions import Fraction as F
from math import ceil,floor
from pathlib import Path
import json
P=Path(__file__).parent
D=10**24
def lo(x):return F(floor(x*D),D)
def hi(x):return F(ceil(x*D),D)
def unit(x):
 assert 1<=x<=2;z=(x-1)/(x+1);q=z;v=F(0)
 for j in range(32):v+=2*q/(2*j+1);q*=z*z
 return v,v+2*q/(65*(1-z*z))
L2=unit(F(2))
def ln(x):
 x=F(x);assert x>0;k=x.numerator.bit_length()-x.denominator.bit_length();y=x/F(2)**k
 if y<1:k-=1;y*=2
 assert 1<=y<2
 a,b=unit(y)
 return lo(a+k*L2[k<0]),hi(b+k*L2[k>=0])
def add(*xs):return sum(x[0]for x in xs),sum(x[1]for x in xs)
def mul(a,x):return tuple(sorted((F(a)*x[0],F(a)*x[1])))
def endpoint(L,U,cap,beta,T=None):
 # cap interval at L, beta interval of entropy affine slope. U upper exact.
 if isinstance(U,tuple):U=U[1]
 if T is None:T=F(ceil((L-U)/cap[1]*10**9)-1,10**9)
 assert T>0 and 1-T*beta[1]>0 and L-T*cap[1]>U
 return T,L-T*cap[1]-U
rows=[]
# Chain: source theorem Pauli floor -3/2 /4 and Bethe -4ln2+1 /4
L=F(-3,8);U=add((F(1,4),)*2,mul(-1,ln(2)));r=5
a=add(ln(F(r+3,2)),mul(F(-1,4),ln(r)));b=ln(r)
cap=add(a,mul(L,b))
T,m=endpoint(L,U,cap,b,F(179,1000))
# unconditioned same pair cover normalized per site: e=global E/site, expectation per bond e
ucap=mul(F(1,2),add(ln(r+3),mul(L-F(1,4),ln(r))))
t0,m0=endpoint(L,U,ln(2),(F(0),)*2);tu,mu=endpoint(L,U,ucap,mul(F(1,2),b))
rows.append(dict(label='chain_calibration',L=str(L),U_upper=str(U[1]),r=r,cap_upper=str(cap[1]),slope_upper=str(b[1]),strict_T=str(T),margin=str(m),dimension_T=str(t0),unconditioned_T=str(tu)))
print(rows[-1])
# Kagome b=2 bonds/site, conditional tree uniform edge coefficient1/2.
L=F(-429,1000);U=F(-4339677,10**7);r=3
a=add(ln(F(r+3,2)),mul(F(-1,4),ln(r)));b=mul(F(1,2),ln(r));cap=add(a,mul(L,b))
T,m=endpoint(L,U,cap,b);t0,_=endpoint(L,U,ln(2),(F(0),)*2)
assert T>t0 and T<F('.00980')<F('.011389')
rows.append(dict(label='kagome_pair_nonwin',L=str(L),U=str(U),r=r,cap_upper=str(cap[1]),T=str(T),margin=str(m),dimension_T=str(t0),prior_bowtie_T='.00980',prior_star_T='.011389'))
print(rows[-1])
(P/'calibration.json').write_text(json.dumps(rows,indent=2)+'\n')
