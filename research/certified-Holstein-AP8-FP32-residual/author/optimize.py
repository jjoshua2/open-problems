from fractions import Fraction as F
from decimal import Decimal,localcontext
import json,math,hashlib,os,pathlib
r=json.load(open('moments.json')); a,b,c,d,e,check=map(int,r['moments'])
assert c==check and r['expanded']==70*math.comb(28,8)
assert sum(v['expanded'] for v in r['ranks'])==r['expanded']
assert sum(v['rows'] for v in r['ranks'])==r['totalRows']
assert [sum(int(v['moments'][j]) for v in r['ranks']) for j in range(6)]==[a,b,c,d,e,check]
p=json.load(open(pathlib.Path(os.environ.get('AP8_PARENT_DIR','/tmp/ap8_m18'))/'moments.json'))
assert (a,b,c)==tuple(20*int(p[key]) for key in ['N','M','S'])
B=F(-111,10); n=65536
def calc(k):
    x=n+46*k;y=k
    N=x*x*a+2*x*y*b+y*y*c
    M=x*x*b+2*x*y*c+y*y*d
    Q=x*x*c+2*x*y*d+y*y*e
    assert N>0
    mu=F(M,4*N)
    if mu>=B:return None
    V=F(N*Q-M*M,16*N*N)
    assert V>=0
    return V/(B-mu),mu,V
best=None
for k in range(-16384,16385):
    z=calc(k)
    if z is None:continue
    key=z[0],abs(k),k
    if best is None or key<best[0]:best=key,z
def out(k,z):
    width,mu,var=z;low=mu-width;S=10**12
    lo=low.numerator*S//low.denominator;hi=-((-mu.numerator*S)//mu.denominator)
    sepl=-10691606481268;sepu=-10691606481267
    def val(f):
        with localcontext() as ctx:
            ctx.prec=40
            return str(Decimal(f.numerator)/Decimal(f.denominator))
    return {'k':k,'coefficient':str(F(k,n)),'mean':val(mu),'variance':val(var),'width':val(width),'meanExact':str(mu),'varianceExact':str(var),'widthExact':str(width),'templeLowerExact':str(low),'groundLowerTicks':lo,'groundUpperTicks':hi,'widthTicks':hi-lo,'gapLowerTicks':sepl-hi,'gapUpperTicks':sepu-lo,'gapWidthTicks':sepu-lo-(sepl-hi)}
p=out(0,calc(0));q=out(best[0][2],best[1]);z={'fixedPole':str(B),'parent':p,'optimized':q,'gateClassWidth1e7':q['gapWidthTicks']<=100_000,'bank19SHA':hashlib.file_digest(open('bank19.json','rb'),'sha256').hexdigest(),'bank20SHA':hashlib.file_digest(open('bank20.json','rb'),'sha256').hexdigest()}
open('optimization.json','w').write(json.dumps(z,indent=2)+'\n');print(json.dumps(z,indent=2))
