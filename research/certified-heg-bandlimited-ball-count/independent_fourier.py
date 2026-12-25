import json,gzip,base64,hashlib
from fractions import Fraction as F
from math import comb,isqrt,prod
from itertools import combinations_with_replacement,product
def p(t,k):
    return sum((-1)**j*comb(4,j)*max(F(0),t+2-j)**(3-k) for j in range(5))*[F(1,4),F(3,4),F(3,2)][k]
def sqrtup(x):
    q=10**12
    return F(isqrt(x.numerator*q*q//x.denominator)+1,q)
def up(x):
    return F(-((-x.numerator*10**12)//x.denominator),10**12)
C={2:F('1.106103066708001'),3:F('.898334428208')}
pi=F('3.141592653589793238462643383279')
# Independent pi bound via 4*atan(1/2)+4*atan(1/3)=pi.
def atan(x,n):
    s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    t=s+(-1)**n*x**(2*n+1)/(2*n+1)
    return min(s,t),max(s,t)
a,b=atan(F(1,2),60);c,e=atan(F(1,3),60)
assert pi<4*(a+c) and 4*(b+e)<pi+F(1,10**30)
for k in (0,1,2):
    for t in (F(0),F(1),F(2)):
        assert p(t,k)==[[(F(1)),F(1,4),F(0)],[F(0),F(-3,4),F(0)],[F(-3),F(3,2),F(0)]][k][int(t)]
assert p(F(0),0)==1 and p(F(0),1)==0
cells=[]
for j in range(48):
    l,r=F(j,24),F(j+1,24)
    cells.append((p(r,0),p(l,0),min(p(l,2),p(r,2)),max(p(l,2),p(r,2)),r*r))
def times(a,b):return min(x*y for x,y in product(a,b)),max(x*y for x,y in product(a,b))
def row(d,R,b):
    v=1/(4*b*b*R*R); norm=1-3*d*v
    assert norm>0
    if d==2: assert (4*b)**2*2<F(19,10)**2
    M=F(0);dmin=None
    for I in combinations_with_replacement(cells,d):
        A=[(c[0],c[1]) for c in I];D=[(c[2],c[3]) for c in I]
        base=F(1),F(1)
        for B in A:base=times(base,B)
        lo,hi=base
        for i in range(d):
            S=D[i]
            for j,B in enumerate(A):
                if i!=j:S=times(S,B)
            lo+=v*S[0];hi+=v*S[1]
        q2=4*b*b*sum(c[4] for c in I)
        den=2/sqrtup(q2)-C[d] if d==2 else 3/q2-2*C[d]
        dmin=den if dmin is None else min(dmin,den)
        den=max(F('.17753'),den) if d==2 else den
        assert den>0
        M=max(M,2*max(lo*lo,hi*hi)/(norm*norm*den))
    mean=(4*pi*norm/(9*b*b)) if d==2 else (2*pi*pi*norm/(9*b**3))
    return up(M),-up(-mean),norm,dmin
from pathlib import Path
data=json.loads(Path('anchors.json').read_text())
raw=base64.b64decode(Path('planar_anchor.b64').read_text())
assert hashlib.sha256(raw).hexdigest()=='0cbd865804e6b48836e6d8fd0e914c59fd4fe34aa08146073ee279ed68e6c5a0'
old=json.loads(gzip.decompress(raw))
for kind in ('finite','tdl'):
    assert all(all(r[k]==s[k] for k in s) for r,s in zip(old[kind],data['anchors2'][kind]))
    assert len(old[kind])==len(data['anchors2'][kind])
for x in data['rows']:
    d,R,b=x['d'],F(x['R']),F(x['b'])
    g,m,n,t=row(d,R,b)
    assert (g,m,n)==tuple(F(x[k]) for k in ('factor','mean_lower','norm'))
    if R==20:
        assert g*20**(d-1)<=F('2.079' if d==2 else '4.978')
        assert m/20**d>=F('.1990' if d==2 else '.1035')
        assert t>F('.17753') if d==2 else t>0
    print('Fourier PASS',d,R,str(g),str(m),flush=True)
print('all16 + all68 prior planar anchors and R>=20 scale PASS')
