from fractions import Fraction as F
from decimal import Decimal,localcontext
import json,math,os,pathlib
r=json.load(open('moments.json'));p=json.load(open('preflight.json'))
a,b,c,d,e,f,g,h,i,cross=map(int,r['moments'])
assert e==cross and r['expanded']==12870*math.comb(23,16)==p['M7Expanded'] and r['totalRows']==p['M7Rows']
assert r['factors']==[(2*64*54+(54+4*k))//(2*(54+4*k)) for k in range(7)]
assert [sum(int(v['moments'][j]) for v in r['ranks']) for j in range(10)]==[a,b,c,d,e,f,g,h,i,cross]
for u,v in zip(r['ranks'],p['ranks']):assert all(u[k]==v[k] for k in ('rank','rows','expanded'))
parent=json.load(open(pathlib.Path(os.environ.get('AP16_PARENT_DIR','/tmp/ap16_center_m5'))/'moments.json'))
assert (a,d,g)==tuple(7*int(parent[key]) for key in ['N','M','S'])
control=json.load(open(pathlib.Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'))/'optimization.json'))['optimized']
assert control['groundUpperTicks']==-22517534741685
n=4194304
def calc(k):
    N=n*n*a+2*n*k*b+k*k*c
    M=n*n*d+2*n*k*e+k*k*f
    Q=n*n*g+2*n*k*h+k*k*i
    assert N>0
    mu=F(M,4*N);V=F(N*Q-M*M,16*N*N);assert V>=0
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
 mu,var=z;S=10**12;hi=-((-mu.numerator*S)//mu.denominator)
 return {'k':k,'coefficient':str(F(k,n)),'mean':val(mu),'variance':val(var),'meanExact':str(mu),'varianceExact':str(var),'groundUpperTicks':hi}
p=out(0,calc(0));q=out(best[0][2],best[1]);gain=control['groundUpperTicks']-q['groundUpperTicks'];ratio=F(q['varianceExact'])/F(control['varianceExact'])
z={'parent':p,'matchedUnweightedControl':control,'optimized':q,'strictUpperGainVsControlTicks':gain,'varianceReductionVsControlPercent':val(100*(1-ratio)),'gateEnergy0005':gain>=5_000_000_000,'gateVarianceNoHigher':ratio<=1,'Bsha':r['Bsha'],'ABsha':r['ABsha'],'groundLower':'none; no certified applicable second pole'}
open('optimization.json','w').write(json.dumps(z,indent=2)+'\n');print(json.dumps(z,indent=2))
