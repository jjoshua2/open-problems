from fractions import Fraction as F
import json
N=10846431479180685183458962640
H=-494083648826721732081304751200
S=22507183190375449087645055469504
mu=F(H,4*N)
V=F(S,16*N)-mu*mu
beta=F(-111,10)
assert mu<beta and V>0
L=mu-V/(beta-mu)
scale=10**12
l=L*scale//1
u=-((-mu*scale)//1)
Slo=F(-10691606481268,scale)
Shi=F(-10691606481267,scale)
glo=Slo-F(u,scale)
ghi=Shi-F(l,scale)
assert F(l,scale)<=L<F(l+1,scale) and F(u-1,scale)<mu<=F(u,scale)
print(json.dumps(dict(mu=str(mu),variance=str(V),beta=str(beta),L=str(L),floor12=int(l),ceil12=int(u),gap_lower12=int(glo*scale),gap_upper12=int(ghi*scale),width12=int((ghi-glo)*scale)),indent=2))
