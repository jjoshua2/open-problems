from fractions import Fraction as F
import json
from decimal import Decimal, localcontext
r=json.load(open('moments.json')); a,b,c,d,e=map(int,r['moments'])
B=F(-11177345839943,10**12)
n=65536
def calc(k):
    x=n+46*k; y=k
    N=x*x*a+2*x*y*b+y*y*c
    M=x*x*b+2*x*y*c+y*y*d
    Q=x*x*c+2*x*y*d+y*y*e
    assert N>0
    mu=F(M,4*N)
    if mu>=B:return None
    V=F(N*Q-M*M,16*N*N)
    assert V>=0
    W=V/(B-mu)
    return W,mu,V
best=None
for k in range(-16384,16385):
    z=calc(k)
    if z is None:continue
    key=z[0],abs(k),k
    if best is None or key<best[0]:best=(key,z)
def out(k,z):
    width,mu,var=z
    low=mu-width
    S=10**12
    lo=low.numerator*S//low.denominator; hi=-((-mu.numerator*S)//mu.denominator)
    def val(f):
        with localcontext() as ctx:
            ctx.prec=35
            return str(Decimal(f.numerator)/Decimal(f.denominator))
    return {'k':k,'coefficient':str(F(k,n)), 'mean':val(mu),'variance':val(var),'width':val(width),'meanExact':str(mu),'varianceExact':str(var),'widthExact':str(width),'groundLowerTicks':lo,'groundUpperTicks':hi,'widthTicks':hi-lo}
p=out(0,calc(0)); q=out(best[0][2],best[1])
z={'fixedPole':str(B),'parent':p,'optimized':q,'intervalWidthGainTicks':p['widthTicks']-q['widthTicks'],'gate005':q['widthTicks']<=5_000_000_000,'stretch001':q['widthTicks']<=1_000_000_000}
open('optimization.json','w').write(json.dumps(z,indent=2)+'\n')
print(json.dumps(z,indent=2))
