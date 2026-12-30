from fractions import Fraction as F
from math import isqrt
import json,re
s=open('exact.log').read();m=re.search(r'EXACT N ([-0-9]+) H ([-0-9]+) H2 ([-0-9]+) nnz (\d+) visits (\d+)',s);assert m
N,H,S,nz,vis=map(int,m.groups());assert N>0 and S>0 and vis<=64*2617648
mu=F(H,N);v=F(S,N)-mu*mu;assert v>=0
scale=10**12
ceil=lambda a:-((-a*scale)//1)
U=ceil(mu);vc=ceil(v);res=isqrt(v.numerator*scale*scale//v.denominator)+1
assert F(res,scale)**2>v
out=dict(N=str(N),H=str(H),H2=str(S),mu=str(mu),variance=str(v),upper12=U,variance_ceil12=vc,variance_ceil24=-((-v*10**24)//1),residual_norm_ceil12=res,gate=U<=-10552200000000,nnz=nz,visits=vis)
print(json.dumps(out,indent=2))
