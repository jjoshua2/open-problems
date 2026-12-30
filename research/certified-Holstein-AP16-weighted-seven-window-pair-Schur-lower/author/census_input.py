from fractions import Fraction as F
import math,json
p=json.load(open('preflight.json'));assert p['status']=='all-P-censuses-passed'
W=list(map(F,p['W']));g=c=F(3,2);R=70;D=10**10
def hi(r):return F(math.isqrt(r*D*D)+1,D)
val={}
for j,w in enumerate(W):
 val[j,0]=[w*r for r in range(R+1)]
 val[j,1]=[w*(r+g*g-g*((c if F(r+1)<=c*c else hi(r+1))+(F(0)if r==0 else F(r)/c if F(r)<=c*c else hi(r))))for r in range(R+1)]
den=math.lcm(*(v.denominator for vs in val.values()for v in vs))
with open('census-input.txt','w') as f:
 f.write(str(den)+'\n')
 for j in range(7):
  for k in (0,1):
   row=[int(den*v)for v in val[j,k]];assert min(row)>-2**63 and max(row)<2**63
   f.write(' '.join(map(str,row))+'\n')
 for s in p['sectors']:
  n=s['n'];th=F(s['theta']);es=list(s['phi']);f.write(f'{n} {s["PcountOrLower"]} {len(es)}\n')
  for e in es:
   B=math.floor((th-F(s['tau'][e]))*den);f.write(f'{e} {B}\n')
