from fractions import Fraction as F
import math,json
p=json.load(open('preflight.json'));qc=json.load(open('census.json'));assert p['status']=='all-P-censuses-passed' and qc['status']=='all-censuses-passed'
W=list(map(F,p['W']));T=list(map(F,p['T']));g=c=F(3,2);lam=F(p['lambda']);R=70;SQ=10**10
def sqrtbr(r):
 z=math.isqrt(r*SQ*SQ);return F(z,SQ),F(z+1,SQ)
up=[(c,c)if F(r+1)<=c*c else sqrtbr(r+1)for r in range(R+1)]
dn=[(F(0),F(0))if r==0 else (F(r)/c,F(r)/c)if F(r)<=c*c else sqrtbr(r)for r in range(R+1)]
val={}
for j,w in enumerate(W):
 val[j,0]=[w*r for r in range(R+1)]
 val[j,1]=[w*(r+g*g-g*(up[r][1]+dn[r][1]))for r in range(R+1)]
denP=math.lcm(*(v.denominator for vs in val.values()for v in vs))
fc=[[g*w*sqrtbr(r)[1]for r in range(R+2)]for w in W]
allphi={int(e):int(x)for s in p['sectors']for e,x in s['phi'].items()}
sh={e:g*g*sum(W[j]for j in range(7)if(e>>j)&1)-lam for e in allphi}
L=math.lcm(*(v.denominator for v in W+T+list(sh.values())+sum(fc,[])))
with open('proof-input.txt','w') as f:
 def row(xs):f.write(' '.join(map(str,xs))+'\n')
 row([L]);row([int(L*w)for w in W]);row([int(L*t)for t in T])
 for z in fc:row([int(L*x)for x in z])
 for j in range(7):
  for k in (0,1):row([int(denP*v)for v in val[j,k]])
 for s,cs in zip(p['sectors'],qc['sectors']):
  n=s['n'];phi={int(k):int(v)for k,v in s['phi'].items()};tau={int(k):F(v)for k,v in s['tau'].items()};th=F(s['theta'])
  row([n,cs['P'],cs['QcCountOrLower'],cs['EPPDirected'],cs['EPQDirected'],len(phi)])
  for e in phi:
   B=math.floor((th-tau[e])*denP);base=tau[e]-lam;ae=[T[j]*F(phi[e^(3<<j)],phi[e])if(e>>j)&3 in(1,2)else F(0)for j in range(6)]
   au=[[g*W[j]*up[r][0]for r in range(R+1)]for j in range(7)];ad=[[g*W[j]*dn[r][0]for r in range(R+1)]for j in range(7)]
   cost=[val[j,e>>j&1]for j in range(7)]
   den=math.lcm(*(z.denominator for z in [base]+ae+sum(cost+au+ad,[])))
   row([e,B,phi[e],int(L*sh[e]),den,int(den*base)])
   row([int(den*h)for h in ae])
   for arr in cost+au+ad:row([int(den*v)for v in arr])
