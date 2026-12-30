"""Fixed seven-window exact adaptive P census. No optimizer or Schur candidate."""
from fractions import Fraction as F
from functools import lru_cache
import itertools as it,math,json,numpy as np,time
g=c=F(3,2);W=[F(x,200) for x in (12,29,38,42,38,29,12)];T=[F(x,200) for x in (10,33,57,57,33,10)]
assert sum(W)==sum(T)==1;R=70;SQ=10**10;lam=F(-334,1000);CAP=1_500_000
def sqrtbr(r):
 z=math.isqrt(r*SQ*SQ);return F(z,SQ),F(z+1,SQ)
up=[(c,c) if F(r+1)<=c*c else sqrtbr(r+1) for r in range(R+1)]
dn=[(F(0),F(0)) if r==0 else (F(r)/c,F(r)/c) if F(r)<=c*c else sqrtbr(r) for r in range(R+1)]
val={}
for j,w in enumerate(W):
 val[j,0]=[w*r for r in range(R+1)]
 val[j,1]=[w*(r+g*g-g*(up[r][1]+dn[r][1])) for r in range(R+1)]
den=math.lcm(*(v.denominator for vs in val.values() for v in vs));iv={j:[int(den*v) for v in vs] for j,vs in val.items()}
res=[]
def save(status):
 out={'status':status,'lambda':str(lam),'W':list(map(str,W)),'T':list(map(str,T)),'g':str(g),'c':str(c),'R':R,'Pcap':CAP,'Qcap':4_000_000,'sectors':res}
 open('preflight.json','w').write(json.dumps(out,indent=2)+'\n')
for n in (1,2,3):
 start=time.monotonic();th=F(3,10) if n<3 else F(-3,20)
 es=[sum(1<<j for j in p)for p in it.combinations(range(7),n)];loc={e:i for i,e in enumerate(es)}
 H=np.zeros((len(es),len(es)))
 for i,e in enumerate(es):
  for j,t in enumerate(T):
   if (e>>j)&3 in (1,2):
    src=j if (e>>j)&1 else j+1;dst=j+1 if src==j else j;p=e^(1<<src)
    assert (-1)**((e&((1<<src)-1)).bit_count()+(p&((1<<dst)-1)).bit_count())==1
    H[i,loc[e^(3<<j)]]=-float(t)
 ev,v=np.linalg.eigh(H);q=[int(z)for z in np.rint(abs(v[:,0])*10**10)];assert min(q)>0
 phi=dict(zip(es,q));tau={e:-sum(t*F(phi[e^(3<<j)],phi[e])for j,t in enumerate(T)if (e>>j)&3 in (1,2))for e in es}
 # Full analytic tail guard checked for every electron configuration/site before census.
 for e in es:
  mins=[min(val[j,(e>>j)&1])for j in range(7)]
  for j,w in enumerate(W):
   lower=w*(F(R+1,2)-g*g-F(1,2))if (e>>j)&1 else w*(R+1)
   assert lower>mins[j] and lower+sum(mins[i]for i in range(7)if i!=j)+tau[e]>th
 row={'n':n,'theta':str(th),'phi':{str(e):phi[e]for e in es},'tau':{str(e):str(tau[e])for e in es},'tailGuards':len(es)*7,'perElectronCounts':[]}
 total=0;complete=True
 for e in es:
  arr=[sorted(iv[j,e>>j&1])for j in range(7)];baseline=sum(z[0]for z in arr);arr=[[x-z[0]for x in z]for z in arr]
  # Exact recurrence, saturate only at remaining global P cap +1, proving strict infeasibility.
  B=math.floor((th-tau[e])*den)-baseline;limit=CAP-total+1
  @lru_cache(maxsize=250000)
  def go(j,b):
   if b<0:return 0
   if j==7:return 1
   if j==6:
    import bisect
    return min(limit,bisect.bisect_right(arr[j],b))
   v=0
   for x in arr[j]:
    if x>b:break
    v+=go(j+1,b-x)
    if v>=limit:return limit
   return v
  count=go(0,B);go.cache_clear();total+=count
  row['perElectronCounts'].append({'mask':e,'countOrLower':count,'saturated':count>=limit})
  if total>CAP:complete=False;break
 row.update({'PcountOrLower':total,'complete':complete,'seconds':time.monotonic()-start})
 res.append(row);save('P-census-passed' if complete else 'P-cap-blocked')
 print(json.dumps({k:row[k]for k in ['n','theta','PcountOrLower','complete','seconds']}) ,flush=True)
 if not complete:break
else:save('all-P-censuses-passed')
