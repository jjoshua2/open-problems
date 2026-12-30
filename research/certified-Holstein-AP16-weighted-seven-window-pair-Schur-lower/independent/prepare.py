from fractions import Fraction as F
import math,json
from pathlib import Path
p=Path('/tmp/ap16_weighted_seven_pair');a=json.load(open(p/'preflight.json'));cs=json.load(open(p/'census.json'))
W=list(map(F,a['W']));T=list(map(F,a['T']));g=c=F(3,2);lam=F(-167,500);R=70;S=10**10
assert sum(W)==sum(T)==1 and F(a['lambda'])==lam
def sqrt(n):
 x=math.isqrt(n*S*S);assert x*x<=n*S*S<(x+1)**2
 return F(x,S),F(x+1,S)
plus=[(c,c) if r+1<=c*c else sqrt(r+1) for r in range(R+1)]
minus=[(F(r,c),F(r,c)) if r<=c*c else sqrt(r) for r in range(R+1)]
cost={(i,o):[w*r if not o else w*(r+g*g-g*(plus[r][1]+minus[r][1])) for r in range(R+1)] for i,w in enumerate(W) for o in (0,1)}
DP=math.lcm(*(v.denominator for ar in cost.values() for v in ar))
fc=[[g*w*sqrt(r)[1] for r in range(72)] for w in W]
phi={int(k):v for s in a['sectors'] for k,v in s['phi'].items()}
sh={e:g*g*sum(W[j]for j in range(7)if e>>j&1)-lam for e in phi}
L=math.lcm(*(v.denominator for v in W+T+list(sh.values())+[x for r in fc for x in r]))
with open('input.txt','w') as out:
 def row(xs):out.write(' '.join(map(str,xs))+'\n')
 row([L]);row([int(L*w)for w in W]);row([int(L*t)for t in T])
 for z in fc:row([int(L*x)for x in z])
 for j in range(7):
  for o in (0,1):row([int(DP*v) for v in cost[j,o]])
 for s,z in zip(a['sectors'],cs['sectors']):
  n=s['n'];th=F(s['theta']);ph={int(k):v for k,v in s['phi'].items()};tau={int(k):F(v)for k,v in s['tau'].items()}
  row([n,z['P'],z['QcCountOrLower'],z['EPPDirected'],z['EPQDirected'],len(ph)])
  for e,v in ph.items():
   hop=[T[j]*F(ph[e^(3<<j)],v) if ((e>>j)&3) in [1,2] else F(0) for j in range(6)]
   assert -sum(hop)==tau[e]
   au=[[g*w*plus[r][0]for r in range(R+1)]for w in W]
   ad=[[g*w*minus[r][0]for r in range(R+1)]for w in W]
   co=[cost[j,(e>>j)&1]for j in range(7)]
   den=math.lcm(*(x.denominator for x in [tau[e]-lam]+hop+[x for ar in co+au+ad for x in ar]))
   row([e,math.floor((th-tau[e])*DP),v,int(L*sh[e]),den,int(den*(tau[e]-lam))]);row([int(den*x)for x in hop])
   for ar in co+au+ad:row([int(den*x)for x in ar])
# same tables expected, independently derived (fixed membership and root convention)
assert Path('input.txt').read_bytes()==(p/'proof-input.txt').read_bytes()
print('independent exact proof tables byte-identical; L',L,'P scale',DP)
