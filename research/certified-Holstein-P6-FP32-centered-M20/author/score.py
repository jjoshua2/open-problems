import json,hashlib,math
from fractions import Fraction as F
from decimal import Decimal,localcontext
m=json.load(open('moments.json'))
N,M,S=(int(m[k]) for k in ('N','M','S'))
assert all(sum(int(r[k]) for r in m['ranks'])==a for k,a in [('norm',N),('eightH',M),('sixtyfourH2',S)])
assert m['ranks'][-1]['rank']==21 and int(m['ranks'][-1]['norm'])==0 and int(m['ranks'][-1]['eightH'])==0 and int(m['ranks'][-1]['sixtyfourH2'])>0
assert sum(r['expanded'] for r in m['ranks'])==m['expanded']==20*math.comb(27,6)
mu=F(M,8*N); V=F(N*S-M*M,64*N*N); beta=F(-84,10);assert V>0 and mu<beta
lo=mu-V/(beta-mu);scale=10**12
L=lo.numerator*scale//lo.denominator; U=-((-mu.numerator*scale)//mu.denominator)
with localcontext() as c:
 c.prec=40
 def val(f):return str(Decimal(f.numerator)/Decimal(f.denominator))
 o={'qSHA256':hashlib.file_digest(open('q20.json','rb'),'sha256').hexdigest(),'beta':str(beta),'mean':val(mu),'variance':val(V),'meanExact':str(mu),'varianceExact':str(V),'templeLowerExact':str(lo),'unroundedWidth':val(mu-lo),'groundLowerTicks':L,'groundUpperTicks':U,'groundWidthTicks':U-L,'gate0000001':U-L<=100_000}
 print(json.dumps(o,indent=2));open('score.json','w').write(json.dumps(o,indent=2)+'\n')
