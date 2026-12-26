import json,sys
from fractions import Fraction as F
data=json.load(open(sys.argv[1]))
out=[]
for q in data[:3]:
 x=F(q['exact']['P1'][0]);r=F(x.numerator*10**9//x.denominator,10**9);assert 0<r<=x and x-r<F(1,10**9)
 out.append(dict(name=q['name'],exact=str(x),bits_floor=str(r),display=float(r)))
assert [q['display']for q in out]==[.564077284,.647339444,.514514100]
print(json.dumps(out,indent=2))
