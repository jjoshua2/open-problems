from fractions import Fraction as F
from decimal import Decimal,localcontext
import json,os,pathlib
r=json.load(open('moments.json'));p=json.load(open('preflight.json'));q=json.load(open('parent-exact.json'))
N,M,S=map(int,[q['N8'],q['M8'],q['S8']]);g1,g2,h1,h2,s1,s2,cross=map(int,r['moments'])
assert h1==cross and g2>0 and [sum(int(v['moments'][j]) for v in r['ranks']) for j in range(7)]==[g1,g2,h1,h2,s1,s2,cross]
for v in r['ranks']:
 t=p['ranks'][v['rank']];assert all(v[k]==t[k] for k in ('rank','rows','expanded'))
raw,total,err,weight=map(int,[r['rawRank5ResidualWeight'],r['totalParentResidualWeight'],r['roundingErrorWeight'],r['roundingWeight']])
assert total==N*N*S-N*M*M and raw<=total and 4*err<=N*N*weight and r['Bnonzero']<=p['rank5Rows']
n=65536
def calc(k):
    NN=n*n*N+2*n*k*g1+k*k*g2
    MM=n*n*M+2*n*k*h1+k*k*h2
    SS=n*n*S+2*n*k*s1+k*k*s2
    assert NN>0
    mu=F(MM,4*NN);V=F(NN*SS-MM*MM,16*NN*NN);assert V>=0
    return mu,V
best=None
for k in range(-16384,16385):
    z=calc(k);key=z[0],abs(k),k
    if best is None or key<best[0]:best=key,z
def val(f):
    with localcontext() as ctx:
        ctx.prec=40
        return str(Decimal(f.numerator)/Decimal(f.denominator))
def out(k,z):
    mu,var=z;scale=10**12;hi=-((-mu.numerator*scale)//mu.denominator)
    return {'k':k,'coefficient':str(F(k,n)),'mean':val(mu),'variance':val(var),'meanExact':str(mu),'varianceExact':str(var),'groundUpperTicks':hi}
par=out(0,calc(0));opt=out(best[0][2],best[1]);assert F(par['meanExact'])==F(q['meanExact']) and F(par['varianceExact'])==F(q['varianceExact'])
gain=par['groundUpperTicks']-opt['groundUpperTicks'];ratio=F(opt['varianceExact'])/F(par['varianceExact'])
o={'parent':par,'optimized':opt,'rank5ResidualWeightPercent':val(100*F(raw,total)),'roundingErrorRelativeRank5':val(F(err,raw)),'strictUpperGainTicks':gain,'varianceReductionPercent':val(100*(1-ratio)),'gateEnergy005':gain>=5_000_000_000,'gateVarianceNoHigher':ratio<=1,'stretchVariance25pct':ratio<=F(3,4),'Bsha':r['Bsha'],'ABsha':r['ABsha'],'groundLower':'none; no certified applicable second pole'}
open('optimization.json','w').write(json.dumps(o,indent=2)+'\n');print(json.dumps(o,indent=2))
