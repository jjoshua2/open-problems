import json,hashlib,math,os,pathlib
from fractions import Fraction as F
from decimal import Decimal,localcontext
m=json.load(open('moments.json'));p=json.load(open('preflight.json'))
N,M,S=(int(m[k]) for k in ('N','M','S'));assert all(sum(int(r[k]) for r in m['ranks'])==a for k,a in [('norm',N),('fourH',M),('sixteenH2',S)])
assert m['ranks'][-1]['rank']==6 and int(m['ranks'][-1]['norm'])==0 and int(m['ranks'][-1]['fourH'])==0 and int(m['ranks'][-1]['sixteenH2'])>0
assert sum(r['expanded'] for r in m['ranks'])==m['expanded']==12870*math.comb(22,16)==p['M6Expanded']
for r,t in zip(m['ranks'],p['ranks']):assert all(r[k]==t[k] for k in ('rank','rows','expanded'))
mu=F(M,4*N);V=F(N*S-M*M,16*N*N);assert V>=0
scale=10**12;U=-((-mu.numerator*scale)//mu.denominator)
parent=json.load(open(pathlib.Path(os.environ.get('AP16_AQ5_DIR','/tmp/ap16_m4_residual'))/'optimization.json'))['optimized']
prior=parent['groundUpperTicks'];assert prior==-22407105745654
gain=prior-U;ratio=V/F(parent['varianceExact'])
with localcontext() as c:
 c.prec=40
 def val(f):return str(Decimal(f.numerator)/Decimal(f.denominator))
 o={'qSHA256':hashlib.file_digest(open('q5.json','rb'),'sha256').hexdigest(),'mean':val(mu),'variance':val(V),'meanExact':str(mu),'varianceExact':str(V),'groundUpperTicks':U,'priorUpperTicks':prior,'strictUpperGainTicks':gain,'varianceReductionPercent':val(100*(1-ratio)),'gateEnergy003':gain>=30_000_000_000,'gateVariance25pct':ratio<=F(3,4),'groundLower':'none (no certified applicable second pole)'}
 print(json.dumps(o,indent=2));open('score.json','w').write(json.dumps(o,indent=2)+'\n')
