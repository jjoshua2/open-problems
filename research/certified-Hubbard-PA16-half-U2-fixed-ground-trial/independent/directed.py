from fractions import Fraction
from math import isqrt
from pathlib import Path
line=Path('peer.log').read_text().splitlines()[-1].split()
N,H,S=map(int,line[1:4])
assert N>0 and S*N>=H*H and H<0
mu=Fraction(H,N);var=Fraction(S*N-H*H,N*N)
ceil=lambda x,k:-((-x.numerator*10**k)//x.denominator)
u=ceil(mu,12);v=ceil(var,24)
assert (u,v)==(-20112711434276,2807846)
# residual norm outward via integer tick square root.
z=var.numerator*10**24;d=var.denominator
r=isqrt(z//d)
if r*r*d<z:r+=1
assert r==1676
print('N',N,'H',H,'H2',S,'mu',mu,'V',var)
print('upper12',u,'variance_ceil24',v,'residual_norm_ceil12',r)
