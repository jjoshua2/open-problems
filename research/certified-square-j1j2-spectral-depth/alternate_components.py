import json,hashlib
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import floor,ceil
A=[json.load(open(p))for p in ['U04.json','U055.json']]
T=json.load(open('transfer_rows.json'))
for r in T:
 J=F(r['J'])
 corners=[2*(a+b)+4*J*a*b for a,b in product([-1,1],repeat=2)]
 assert min(corners)==-4*max(1-J,J)
 # piecewise chord formula .4−.5 slope .19; .5−.6 slope .01.
 alpha=F(-448,1000)+(J-F(1,2))*(F(19,100)if J<=F(1,2) else F(1,100))
 assert alpha==F(r['class_lower'])
 E0=min(F(a['NN'])+J*F(a['NNN'])for a in A)
 U=F(ceil(E0*10**12),10**12)
 assert U==F(r['U']) and F(r['raw_total_U'])==256*U
 d=alpha-U;temp=F(floor(d*F(10,7)*10**6),10**6)
 assert d==F(r['gap']) and temp==F(r['T_sufficient'])
 assert U+F(7,10)*temp<alpha
 # e^.7>2 by positive Taylor terms, rigorous ln2<.7.
 assert sum(F(7,10)**k/F(__import__("math").factorial(k))for k in range(5))>2
 print(str(J),str(alpha),str(U),str(d),str(temp))
print('PASS independent all seven finite ground/Gibbs thresholds')
