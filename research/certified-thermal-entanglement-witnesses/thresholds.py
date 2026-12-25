from fractions import Fraction as F
from math import factorial
assert sum(F(7,10)**k/factorial(k)for k in range(4))>2
assert sum(F(11,10)**k/factorial(k)for k in range(6))>3
rows=[
('Honeycomb .25 depth>=7','-.422','-.426719952',F(7,10)),
('Honeycomb .30 depth>=7','-.4145','-.416295983',F(7,10)),
('Shastry .8 depth>=7','-.425','-.430736149',F(7,10)),
('Kagome depth>=7','-.4218','-.4339677',F(7,10)),
('Honeycomb .25 depth>=6','-.40625','-.426719952',F(7,10)),
('Honeycomb .30 depth>=6','-.40625','-.416295983',F(7,10)),
('Honeycomb .25 depth>=4','-.375','-.426719952',F(7,10)),
('Honeycomb .30 depth>=4','-.375','-.416295983',F(7,10)),
('Shastry depth>=3','-.410','-.430736149',F(7,10)),
('Kagome depth>=6','-.410','-.4339677',F(7,10)),
('Crossed-ruby half arbitrary original ring products','-.4912','-.493540241',F(7,10)),
('Crossed-ruby half stronger alternate original ring products',F(-6477346558571,13194139533312),'-.493540241',F(7,10)),
('Checkerboard S1 fixed uncrossed plaquette separable','-1.5005','-1.518322247',F(11,10)),
]
for name,C,U,b in rows:
 g=F(C)-F(U);t=g/b; q=t.numerator*10**8//t.denominator;assert F(q,10**8)<=t
 print(name,'gap',g,'Tmax',t,'decimal_floor',f'{q/10**8:.8f}')
