from fractions import Fraction as F
# Independently rerun prior neutral cap checker 65b5d5c95cf9c3857fd87393a6d2b45134fbb0bc.
# Decimal ceilings below are outward rational ceilings of its exact caps.
a=F(1,10000); b=F(100,99); X=F(1,100)
assert a<=F(1,200)
assert F(1,1)/(1-2*a)<b
# source |Psi| <= .51 V: -ln(1-.2) <= .2+.2^2/[2*(1-.2)]=.225
# atomic log <= a/(1-a) (larger safe bound 2a for a small);
# two interaction logs <=.45V + atomic <=.0002V.
assert 2*(F(1,5)+F(1,5)**2/(2*(1-F(1,5))))+2*a < F(51,100)
rows=[('chain',2,F(9,2),F(5,4),F(150541,1000000)),('square',4,F(17,2),F(7,6),F(97385,1000000)),('cubic',6,F(12),F(10,9),F(75981,1000000))]
for name,z,T,r,neutral in rows:
 s=F(283,200)/T
 assert F(283,200)**2>2
 p=z*s*r; q=p*b/(1-X)
 assert 0<p<q<1
 charged=a*b*r/(1-X)*((1-q)**-2-1)
 assert charged<X and neutral+X<1-1/r
 print(name,'p=',p,'q=',q,'tree cap=',float(charged),'neutral+X=',neutral+X,'deletion margin=',1-1/r-neutral-X)
 # Negative control on dropping the source penalty: charged cap would exceed X.
 assert charged/a > X
# Cauchy centered Chernoff at u=m a^2/(4*.51), m<=1, u<=a/2
assert a*a/(4*F(51,100)) <= a/2
assert 4*F(102,100)/a**2==408000000
print('exact checks pass')
