from fractions import Fraction as F
from math import isqrt,prod
from itertools import combinations_with_replacement
import json
C2=F('1106103066708001/1000000000000000')
C3=F('898334428208/1000000000000')
PI_LO=F('3.141592653589793238462643383279')
PI_HI=F('3.141592653589793238462643383280')
def ataninverse(n,N):
    x=F(1,n);p=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(N))
    q=p+(-1)**N*x**(2*N+1)/(2*N+1)
    return min(p,q),max(p,q)
a,b=ataninverse(5,30);c,e=ataninverse(239,12)
assert PI_LO<=16*a-4*e and 16*b-4*c<=PI_HI
def sqrtup(x):
    S=10**12;a=isqrt(x.numerator*S*S//x.denominator)
    return F(a+1,S)
def p(t):return 1-F(3,2)*t*t+F(3,4)*t**3 if t<=1 else (2-t)**3/4
def pp(t):return -3+F(9,2)*t if t<=1 else F(3,2)*(2-t)
def box(d,M):
    z=[]
    for i in range(2*M):
        a=F(i,M);b=F(i+1,M)
        z.append((p(b),p(a),min(pp(a),pp(b)),max(pp(a),pp(b)),b*b))
    for I in combinations_with_replacement(z,d):
        lo=prod(j[0]for j in I);hi=prod(j[1]for j in I)
        dl=dh=F(0)
        for i,v in enumerate(I):
            l=prod(w[0]for j,w in enumerate(I)if j!=i)
            h=prod(w[1]for j,w in enumerate(I)if j!=i)
            vals=[x*y for x in (l,h)for y in (v[2],v[3])]
            dl+=min(vals);dh+=max(vals)
        yield lo,hi,dl,dh,sum(j[4]for j in I)
def ceil(x,S=10**12):return F(-((-x.numerator*S)//x.denominator),S)
def calc(d,R,b,M=24):
    R,b=F(R),F(b);v=1/(4*b*b*R*R);norm=1-3*d*v
    if norm<=0:return None
    if d==2:assert 4*b*sqrtup(F(2))<=F(19,10)
    highest=F(0)
    for lo,hi,dl,dh,t2 in box(d,M):
        Q2=4*b*b*t2
        den=max(F(17753,100000),2/sqrtup(Q2)-C2)if d==2 else 3/Q2-2*C3
        if den<=0:return None
        mx=max(abs(lo+v*dl),abs(hi+v*dh))
        highest=max(highest, 2*mx*mx/(norm*norm*den))
    meanlo=(4*PI_LO/(9*b*b)*norm)if d==2 else (2*PI_LO**2/(9*b**3)*norm)
    return dict(d=d,R=str(R),b=str(b),grid=M,mean_lower=str(-ceil(-meanlo)),factor=str(ceil(highest)),norm=str(norm))
rows=[]
for d,Rs in [(2,[(4,'1/3'),(5,'1/3'),(6,'8/25'),(8,'53/200'),(10,'43/200'),(15,'29/200'),(20,'11/100'),(30,'3/40'),(50,'9/200'),(100,'1/50')]),(3,[(10,'7/40'),(15,'3/20'),(20,'23/200'),(30,'3/40'),(50,'9/200'),(100,'1/40')])]:
 for R,b in Rs:
    row=calc(d,R,b);print(row,flush=True);rows.append(row)
from pathlib import Path
assert rows==json.loads(Path('fourier_rows.json').read_text())
print('all16 exact bandlimited interval envelopes PASS')
