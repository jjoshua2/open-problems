from fractions import Fraction as F
from itertools import product
from math import comb,isqrt
from collections import Counter
import json,sys
c=[2,1,-1,-2,-1,1]
sig=[abs(-c[x]-c[y]) for x in range(6)for y in range(6) if (x,y)<((x+3)%6,(y+3)%6)]
cnt=Counter(sig);assert cnt=={4:1,3:4,2:4,1:4,0:5}
# exact max projection overlap by momentum-pair occupancy sector.
alpha=[F(0)]*57;witness=[None]*57
for sizes in product(*(range(cnt[s]+1)for s in range(5))):
 if sum(sizes)!=13:continue
 base=-sum(s*n for s,n in enumerate(sizes));counts={(0,0):1}
 for sigma,n in enumerate(sizes):
  new={}
  for (cost,p),m in counts.items():
   for j in range(n+1):
    key=(cost+2*sigma*j,(p+j)%2);new[key]=new.get(key,0)+m*comb(n,j)
  counts=new
 assert sum(counts.values())==2**13
 for d in range(57):
  vals=[sum(m for (cost,par),m in counts.items() if par==p and base+cost<=-28+d)for p in (0,1)]
  a=F(max(vals),2**12)
  if a>alpha[d]:alpha[d]=a;witness[d]=sizes
assert alpha[0]==F(1,4096) and alpha[-1]==1 and all(a<=b for a,b in zip(alpha,alpha[1:]))
print('spectral overlap',[(i,str(alpha[i]),witness[i])for i in range(57)],flush=True)
def up(x):return F((x*10**12).__ceil__(),10**12)
rows=json.loads(sys.argv[1]);prev=json.loads(sys.argv[2]);out=[]
for r in rows:
 V=F(r['V']);T=F(r['T']);e=36*F(r['Eupper']);Clo=F(r['matching'][0]);Khi=e-36*V*Clo
 deficit=max(F(0),Khi+28)
 best=(F(1),-1,F(1),F(1))
 for d,a in enumerate(alpha[:-1]):
  q=min(F(1),deficit/(d+1))
  if q>=1-a:cap=F(1)
  else:
   rad=a*(1-q)*(1-a)*q
   root=F(isqrt(rad.numerator*10**40//rad.denominator)+1,10**20)
   cap=min(F(1),up(a*(1-q)+(1-a)*q+2*root))
  best=min(best,(cap,d,a,q))
 old=F(next(x['selected']for x in prev if x['V']==r['V']and x['T']==r['T']))
 out.append(dict(V=r['V'],T=r['T'],Kdeficit=str(deficit),old=str(old),spectral=str(best[0]),selected=str(min(old,best[0])),d=best[1],alpha=str(best[2]),q=str(best[3])))
 print(r['V'],r['T'],float(old),float(best[0]),best[1],flush=True)
print('ROWS',json.dumps(out,separators=(',',':')))
