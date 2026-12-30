from fractions import Fraction as F
from pathlib import Path
# Independent physical scatter output from prior fully audited frozen trial;
# not author's current temple constants.
_,N,H,S,ext,_=Path('/tmp/ap8_peer/variance_peer.log').read_text().splitlines()
N,H,S,ext=map(int,(N,H,S,ext))
mu=F(H,N*4)
variance=F(S*N-H*H,16*N*N)
assert ext>0 and variance>0
beta=F(-111,10)
assert mu<beta
L=mu-variance/(beta-mu)
scale=10**12
floor=L.numerator*scale//L.denominator
ceil=-((-mu.numerator*scale)//mu.denominator)
assert F(floor,scale)<=L<F(floor+1,scale)
assert F(ceil-1,scale)<mu<=F(ceil,scale)
# inherited independent scalar interval
sep_lo=-10691606481268;sep_hi=-10691606481267
gaplo=sep_lo-ceil;gaphi=sep_hi-floor
print('mu',mu,'variance',variance,'L',L)
print('physical floor/ceil ticks',floor,ceil,'gap ticks',gaplo,gaphi,'width ticks',gaphi-gaplo)
assert (floor,ceil,gaplo,gaphi,gaphi-gaplo)==(-11395477276194,-11388161391493,696554910225,703870794927,7315884702)
