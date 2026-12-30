from fractions import Fraction as F
from decimal import Decimal,localcontext
import json,math,hashlib,os,pathlib
r=json.load(open('moments.json')); a,b,c,d,e,check=map(int,r['moments']);pre=json.load(open('preflight.json'))
assert c==check and r['expanded']==12870*math.comb(23,16)==pre['M7Expanded'] and r['totalRows']==pre['M7Rows']
assert [sum(int(v['moments'][j]) for v in r['ranks']) for j in range(6)]==[a,b,c,d,e,check]
for i,j in zip(r['ranks'],pre['ranks']): assert all(i[k]==j[k] for k in ('rank','rows','expanded'))
p=json.load(open(pathlib.Path(os.environ.get('AP16_PARENT_DIR','/tmp/ap16_center_m5'))/'moments.json'))
assert (a,b,c)==tuple(7*int(p[key]) for key in ['N','M','S'])
n=65536
def calc(k):
    x=n+90*k;y=k
    N=x*x*a+2*x*y*b+y*y*c
    M=x*x*b+2*x*y*c+y*y*d
    Q=x*x*c+2*x*y*d+y*y*e
    assert N>0
    mu=F(M,4*N); V=F(N*Q-M*M,16*N*N); assert V>=0
    return mu,V
best=None
for k in range(-16384,16385):
    z=calc(k)
    key=z[0],abs(k),k
    if best is None or key<best[0]:best=key,z
def val(f):
 with localcontext() as ctx:
    ctx.prec=40
    return str(Decimal(f.numerator)/Decimal(f.denominator))
def out(k,z):
    mu,var=z;S=10**12;hi=-((-mu.numerator*S)//mu.denominator)
    return {'k':k,'coefficient':str(F(k,n)),'mean':val(mu),'variance':val(var),'meanExact':str(mu),'varianceExact':str(var),'groundUpperTicks':hi}
p=out(0,calc(0));q=out(best[0][2],best[1]);gain=p['groundUpperTicks']-q['groundUpperTicks'];ratio=F(q['varianceExact'])/F(p['varianceExact'])
bestprior=json.load(open(pathlib.Path(os.environ.get('AP16_PRIOR_RESIDUAL','/tmp/ap16_m4_residual'))/'optimization.json'))['optimized'];assert F(bestprior['varianceExact'])<F(p['varianceExact'])
z={'beatsBestPriorVariance':F(q['varianceExact'])<F(bestprior['varianceExact']),'parent':p,'optimized':q,'strictUpperGainTicks':gain,'varianceReductionPercent':val(100*(1-ratio)),'gateEnergy002':gain>=20_000_000_000,'gateVariance25pct':ratio<=F(3,4),'bank6SHA':hashlib.file_digest(open('bank6.json','rb'),'sha256').hexdigest(),'bank7StreamSHA':open('bank7.sha256').read().split()[0],'groundLower':'none; no certified applicable second pole'}
open('optimization.json','w').write(json.dumps(z,indent=2)+'\n');print(json.dumps(z,indent=2))
