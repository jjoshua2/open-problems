import json,hashlib,os,pathlib
from fractions import Fraction as F
from decimal import Decimal,localcontext
r=json.load(open('correction.json'));s=json.load(open('selection-receipt.json'));p=json.load(open('parent-exact.json'));pre=json.load(open('preflight.json'))
N0,M0,S0=map(int,[p['N8'],p['M8'],p['S8']]);cor=list(map(int,r['corrections']));nd,cross1,cross2,md,sc,sd=cor
assert cross1==cross2 and cor==[sum(int(t['moments'][j]) for t in r['ranks']) for j in range(6)]
N,M,S=map(int,[r['N'],r['M'],r['S']]);assert (N,M,S)==(N0+nd,M0+2*cross1+md,S0+2*sc+sd)
assert r['reachableRows']==sum(t['rows'] for t in r['ranks'])<=pre['maxReachable'] and r['ranks'][-1]['rows']<=pre['maxRank8']
assert s['selected']==65536 and s['rank7Rows']==pre['rank7Rows'] and int(s['scoreTotal'])==int(p['rank7Score7'])
sha=hashlib.file_digest(open('selection.tsv','rb'),'sha256').hexdigest();assert sha==open('selection.sha256').read().split()[0]
delta=json.load(open('delta.json'));assert len(delta)==65536
mu=F(M,4*N);V=F(N*S-M*M,16*N*N);assert N>0 and V>=0
control=json.load(open(pathlib.Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'))/'optimization.json'))['optimized']
jacobi=json.load(open(pathlib.Path(os.environ.get('AP16_JACOBI_DIR','/tmp/ap16_m5_jacobi'))/'optimization.json'))['optimized'];assert jacobi['groundUpperTicks']==-22517597625191
scale=10**12;U=-((-mu.numerator*scale)//mu.denominator);gain=jacobi['groundUpperTicks']-U;ratio=V/F(control['varianceExact'])
def val(f):
 with localcontext() as ctx:
  ctx.prec=40
  return str(Decimal(f.numerator)/Decimal(f.denominator))
out={'selectionSHA':sha,'deltaSHA':hashlib.file_digest(open('delta.json','rb'),'sha256').hexdigest(),'coveragePercent':val(100*F(int(s['scoreCaptured']),int(s['scoreTotal']))),'mean':val(mu),'variance':val(V),'meanExact':str(mu),'varianceExact':str(V),'groundUpperTicks':U,'strictUpperGainVsJacobiTicks':gain,'varianceReductionVsUnweightedPercent':val(100*(1-ratio)),'gateEnergy0005':gain>=5_000_000_000,'gateVarianceNoHigher':ratio<=1,'stretchVariance25pct':ratio<=F(3,4),'groundLower':'none; no certified applicable second pole'}
open('score.json','w').write(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
