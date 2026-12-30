from pathlib import Path
from fractions import Fraction as F
from math import factorial,comb,lcm
from itertools import product
import json
p=[[[sum(F(comb(r,k),factorial(s-k))*d**(r-k)*(-d)**(s-k) for k in range(min(r,s)+1)) for s in range(8)] for r in range(8)] for d in (F(-3,4),F(3,4))]
for r,s in product(range(8),repeat=2):assert p[0][r][s]/factorial(r)==p[1][s][r]/factorial(s)
w={(r,a,s,b):p[0][r][s]*p[1][a][b] for r,a,s,b in product(range(8),repeat=4) if r+a<=7 and s+b<=7}
J=lcm(*(v.denominator for v in w.values()));assert J==150323855360
for (r,a,s,b),v in w.items():assert v/factorial(r)/factorial(a)==w[b,s,a,r]/factorial(s)/factorial(b)
ints=[int(J*w.get(k,0)) for k in product(range(8),repeat=4)]
mx=max(map(abs,ints));assert mx==1168873614720 and 4*16*36*mx*10**13<2**125
Path('overlap-int.txt').write_text(str(J)+'\n'+' '.join(map(str,ints))+'\n')
Path('overlaps.json').write_text(json.dumps(dict(J=J,maxJW=mx,entries=len(w),rowBound=str(4*16*36*mx*10**13),P=[[[str(v) for v in row] for row in a] for a in p]),indent=2)+'\n')
z=[sum(F(-9,16)**i/factorial(i) for i in range(n+1)) for n in (101,100)]
ticks=[int(v*2**48) for v in z];assert 0<z[0]<z[1]<1 and ticks[0]==ticks[1]
Path('zhat.txt').write_text(str(ticks[0])+'\n')
Path('exponent.json').write_text(json.dumps(dict(lower=str(z[0]),upper=str(z[1]),zhat_num=ticks[0],zhat_den=2**48),indent=2)+'\n')
