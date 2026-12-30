from pathlib import Path
from struct import iter_unpack
from fractions import Fraction as F
import json,hashlib, math
src=Path('../p36_u4_upper')
s=json.loads((src/'source-P36-U4.json').read_text())
assert s['model']=='Hubbard' and s['lattice']=='square' and s['n_sites']==36 and s['boundary']=='P' and s['params']=={'Nf':18,'U':4}
x=[v for v, in iter_unpack('<d',(src/'transfer-native.bin').read_bytes())]
q=list(map(int,(src/'transfer-q.txt').read_text().splitlines()))
assert len(x)==len(q)==298480 and all(map(math.isfinite,x))
m=max(x,key=abs)
assert m>0
mn,md=m.as_integer_ratio()
ties=0
for a,b in zip(x,q):
 n,d=a.as_integer_ratio()
 num=abs(n)*10**12*md
 den=d*mn
 c,r=divmod(num,den)
 ties+=2*r==den
 if 2*r>=den:c+=1
 assert b==(c if n>=0 else -c)
assert max(map(abs,q))==10**12
print('All 298480 native ties-away integers exact; sign normalized; exact halfway count',ties)
# Worst bound on every sum, based on complete physical count and <=36*56+1296 diag bound (6480 conservative).
B=(949854514+298480)*6480*10**24
assert B<2**127
print('Conservative integer accumulation absolute sum bound',B)
