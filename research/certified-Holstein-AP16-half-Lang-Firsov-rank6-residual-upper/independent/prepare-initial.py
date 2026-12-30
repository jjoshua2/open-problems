from pathlib import Path
from fractions import Fraction as F
from math import factorial,comb,lcm
import json
# Alternate Weyl inverse-factorial polynomial via binomial identity.
p=[]
for d in (F(-3,4),F(3,4)):
 p.append([[sum(F(comb(r,k),factorial(s-k))*d**(r-k)*(-d)**(s-k) for k in range(min(r,s)+1)) for s in range(7)] for r in range(7)])
for t in range(2):
 assert p[t][0][0]==1
 for r in range(7):
  for s in range(7):assert p[t][r][s]/factorial(r)==p[1-t][s][r]/factorial(s)
L=lcm(*(v.denominator for a in p for row in a for v in row));pl=[[[int(v*L) for v in row] for row in a] for a in p]
assert all(F(pl[t][r][s],L)==p[t][r][s] for t in range(2) for r in range(7) for s in range(7))
mx=max(abs(v) for a in pl for row in a for v in row);upper=4*16*28*mx*mx*10**15
assert upper<2**125
Path('overlaps.json').write_text(json.dumps(dict(L=L,maxPL=mx,hopRowBound=str(upper),P=[[[str(v) for v in row] for row in a] for a in p]),indent=2)+'\n')
Path('overlap-int.txt').write_text(str(L)+'\n'+'\n'.join(' '.join(map(str,row)) for a in pl for row in a)+'\n')
print('exact complete 72 Weyl overlap entries and reverse identities')

# Independent direct term alternating Taylor100/101 and fixed rational floor.
z=[sum(F(-9,16)**i/factorial(i) for i in range(n+1)) for n in (101,100)]
assert 0<z[0]<z[1]<1
ticks=[(v*2**48).numerator//(v*2**48).denominator for v in z];assert ticks[0]==ticks[1]
Path('zhat.txt').write_text(str(ticks[0])+'\n')
Path('exponent.json').write_text(json.dumps(dict(lower=str(z[0]),upper=str(z[1]),zhat_num=ticks[0],zhat_den=2**48),indent=2)+'\n')
