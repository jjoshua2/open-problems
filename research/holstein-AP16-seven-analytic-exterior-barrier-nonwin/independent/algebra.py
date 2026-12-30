"""Independent exact exterior contraction, no new row scoring."""
from fractions import Fraction as F
import json
p=json.load(open('/tmp/ap16_weighted_seven_pair/preflight.json'));s=next(s for s in p['sectors'] if s['n']==3)
W=list(map(F,p['W']));T=list(map(F,p['T']));phi={int(k):int(v) for k,v in s['phi'].items()};tau={int(k):F(v) for k,v in s['tau'].items()}
assert len(phi)==35 and all(v>0 for v in phi.values()) and F(s['theta'])==F(-3,20) and F(p['lambda'])==F(-167,500)
out={}
for m,v in phi.items():
 assert m.bit_count()==3
 a=F(0)
 for j in range(6):
  if ((m>>j)^(m>>(j+1)))&1:
   i=j if (m>>j)&1 else j+1;k=j+1 if i==j else j
   tmp=m^(1<<i);sign=(-1)**((m&((1<<i)-1)).bit_count()+(tmp&((1<<k)-1)).bit_count());assert sign==1
   y=tmp|(1<<k);assert y in phi
   a+=T[j]*F(phi[y],v)
 assert a==-tau[m] and a<F(33,50);out[m]=a
A=json.load(open('/tmp/ap16_seven_analytic_barrier/algebra.json'))
assert {str(k):str(v) for k,v in out.items()}==A['electronRatios']
S=[sum(W[j] for j in range(7) if m>>j&1) for m in phi]
rho=F(49,50);lo=F(9,4)*min(S)+F(167,500);hi=F(9,4)*max(S)+F(167,500)
const=F(33,50)+(F(57,8)+F(3,10**10))*max(S)
assert const<=F(608,125)
margin=rho*(7+lo)-F(3,8)*7-F(608,125)
low=F(184,1000)-(1-rho)*(7+hi)
assert margin>0 and low>0
R=dict(ratios={str(k):str(v) for k,v in out.items()},max_ratio=str(max(out.values())),s_range=list(map(str,(min(S),max(S)))),D_add=list(map(str,(lo,hi))),Aconstant=str(const),high_margin=str(margin),low_margin=str(low),theta=s['theta'],rho=str(rho))
open('peer-algebra.json','w').write(json.dumps(R,indent=2)+'\n');print(json.dumps(R,indent=2))
