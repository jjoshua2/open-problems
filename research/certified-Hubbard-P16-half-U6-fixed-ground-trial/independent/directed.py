from fractions import Fraction
from math import isqrt
from pathlib import Path
line=Path('peer.log').read_text().splitlines()[-1].split()
N,H,S=map(int,line[1:4])
assert N>0 and S*N>=H*H and H<0
mu=Fraction(H,N);var=Fraction(S*N-H*H,N*N)
ceil=lambda x,k:-((-x.numerator*10**k)//x.denominator)
u=ceil(mu,12);v=ceil(var,24)
assert (u,v)==(-10552217991567,462202029)
# residual norm outward via integer tick square root.
z=var.numerator*10**24;d=var.denominator
r=isqrt(z//d)
if r*r*d<z:r+=1
assert r==21499
print('N',N,'H',H,'H2',S,'mu',mu,'V',var)
print('upper12',u,'variance_ceil24',v,'residual_norm_ceil12',r)
g=Fraction(-1055220,100000)
assert Fraction(u,10**12)<=g
print('locked gate PASS margin',g-Fraction(u,10**12))
ed=Fraction(-10552208,10**6)
assert ed>Fraction(u,10**12)
print('printed ED exceeds certified trial upper by',ed-Fraction(u,10**12))
