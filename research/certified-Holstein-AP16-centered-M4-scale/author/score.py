import json,hashlib,math
from fractions import Fraction as F
from decimal import Decimal,localcontext
m=json.load(open('moments.json'));p=json.load(open('preflight.json'))
N,M,S=(int(m[k]) for k in ('N','M','S'))
assert all(sum(int(r[k]) for r in m['ranks'])==a for k,a in [('norm',N),('fourH',M),('sixteenH2',S)])
assert m['ranks'][-1]['rank']==5 and int(m['ranks'][-1]['norm'])==0 and int(m['ranks'][-1]['fourH'])==0 and int(m['ranks'][-1]['sixteenH2'])>0
assert sum(r['expanded'] for r in m['ranks'])==m['expanded']==12870*math.comb(21,16)==p['M5Expanded']
for r,t in zip(m['ranks'],p['ranks']):assert r['rank']==t['rank'] and r['rows']==t['rows'] and r['expanded']==t['expanded']
mu=F(M,4*N);V=F(N*S-M*M,16*N*N);assert V>=0
scale=10**12
U=-((-mu.numerator*scale)//mu.denominator)
prior=-22303858429643;gain=prior-U
with localcontext() as c:
 c.prec=40
 def val(f):return str(Decimal(f.numerator)/Decimal(f.denominator))
 o={'qSHA256':hashlib.file_digest(open('q4.json','rb'),'sha256').hexdigest(),'mean':val(mu),'variance':val(V),'meanExact':str(mu),'varianceExact':str(V),'groundUpperTicks':U,'priorUpperTicks':prior,'strictUpperGainTicks':gain,'gate001':gain>=10_000_000_000,'groundLower':'none (no certified applicable second pole)'}
 print(json.dumps(o,indent=2));open('score.json','w').write(json.dumps(o,indent=2)+'\n')
