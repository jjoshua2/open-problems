import json
from fractions import Fraction as F
from decimal import Decimal,localcontext
r=json.load(open('moments.json'));p=json.load(open('parent-exact.json'));pre=json.load(open('preflight.json'))
N,M,S=map(int,[p['N'],p['M'],p['S']]);g1,g2,h1,h2,s1,s2,cross=map(int,r['moments']);assert h1==cross and g2>0
assert [sum(int(x['moments'][j]) for x in r['ranks']) for j in range(7)]==[g1,g2,h1,h2,s1,s2,cross]
for v in r['ranks']:assert v['rows']==pre[f'rank{v["rank"]}Rows'] and v['expanded']==pre[f'rank{v["rank"]}Expanded']
raw,total,err,w=map(int,[r['rawRank6'],r['totalParentResidual'],r['roundingError'],r['roundingWeight']]);assert raw==int(p['rank6Raw']) and total==int(p['totalRaw']) and 4*err<=65536**2*N*N*w
D=65536
def calc(k):
 NN=N+2*k*g1+k*k*g2;MM=M+2*k*h1+k*k*h2;SS=S+2*k*s1+k*k*s2;assert NN>0
 mu=F(MM,4*NN);V=F(NN*SS-MM*MM,16*NN*NN);assert V>=0
 return mu,V
best=None
for k in range(-16384,16385):
 z=calc(k);key=z[0],abs(k),k
 if best is None or key<best[0]:best=key,z
def val(f):
 with localcontext() as ctx:
  ctx.prec=40;return str(Decimal(f.numerator)/Decimal(f.denominator))
def out(k,z):
 mu,var=z;U=-((-mu.numerator*10**12)//mu.denominator);return {'k':k,'coefficientNormalized':str(F(k,D)),'mean':val(mu),'variance':val(var),'meanExact':str(mu),'varianceExact':str(var),'groundUpperTicks':U}
par=out(0,calc(0));opt=out(best[0][2],best[1]);assert F(par['meanExact'])==F(p['meanExact']) and F(par['varianceExact'])==F(p['varianceExact'])
gain=par['groundUpperTicks']-opt['groundUpperTicks'];ratio=F(opt['varianceExact'])/F(par['varianceExact'])
o={'parent':par,'optimized':opt,'rank6ResidualWeightPercent':val(100*F(raw,total)),'roundingErrorRelativeRank6':val(F(err,raw)),'strictUpperGainTicks':gain,'varianceReductionPercent':val(100*(1-ratio)),'gateEnergy01':gain>=10_000_000_000,'gateVarianceNoHigher':ratio<=1,'stretchVariance25pct':ratio<=F(3,4),'B6sha':r['B6sha'],'AB6sha':r['AB6sha'],'groundLower':'none new; no certified applicable second pole'}
open('optimization.json','w').write(json.dumps(o,indent=2)+'\n');print(json.dumps(o,indent=2))
