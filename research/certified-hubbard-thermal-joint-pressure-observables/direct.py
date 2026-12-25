import json,sys
from fractions import Fraction as F
from pathlib import Path
# read archived primary pressure rows and new results
R={}
for p in ['qmbl_hubbard_gt_patch/combined.json','qmbl_hubbard_gt_doped/combined.json']:
 for x in json.load(open(p)):
  R[(F(x.get('n',1)),x['U'],F(x['T']))]=(F(x['new_combined']),F(x['upper']))
G={(F(1),2):(F('-1.354463625'),F('-1.1483222')),(F(1),4):(F('-1.08778831'),F('-.8086979')),(F(1),8):(F('-.68915834'),F('-.48756')),(F(1),12):(F('-.49138667'),F('-.34140')),(F('.3'),4):(F('-.934011917'),F('-.86609')),(F('.6'),8):(F('-1.250316562360665'),F('-.92522784')),(F('.875'),6):(F('-1.077623566'),F('-.7441456635'))}
free={tuple(map(F,k.split(':'))):F(v)for k,v in json.loads(sys.argv[2]).items()}
from collections import Counter
sys.path.insert(0,'qmbl_hubbard_gt_patch')
from intervals import log
out=[]
for r in json.loads(sys.argv[1]):
 n=F(r['n']);u=r['U'];t=F(r['T']);p=n/2;d0=p*p;H=(-2*(p*log(p)+(1-p)*log(1-p))).upper()
 l,h=R[n,u,t]; dl=F(0);du=d0;sl=F(0);su=H;el=G[n,u][0];eu=u*d0
 # standalone secants in U at same T only (negative U half PH; U0 free lower)
 A=[(b,x)for (a,b,c),(x,y)in R.items()if a==n and c==t]
 if n==1:A += [(-b,x-F(b,2))for b,x in A]
 A.append((0,free[n,t]))
 for b,x in A:
  if b<u:du=min(du,(h-x)/(u-b))
  if b>u:dl=max(dl,(x-h)/(b-u))
 # standalone secants in T at fixed U
 for (a,b,c),(x,y)in R.items():
  if (a,b)!=(n,u):continue
  if c<t:sl=max(sl,(x-h)/(t-c));el=max(el,(t*x-c*h)/(t-c))
  if c>t:su=min(su,(h-x)/(c-t));eu=min(eu,(c*h-t*x)/(c-t))
 sl=max(sl,(G[n,u][0]-h)/t);su=min(su,(eu-l)/t);eu=min(eu,h+t*su)
 dl=max(dl,el/u)
 v=list(map(F,r['new']));d=[dl,du,sl,su,el,eu]
 # Because joint printed to 1e-6 outward, compare only material (>1e-6) separate improvements.
 j=[v[i]for i in [0,1,2,3,6,7]]
 for i in range(6):assert (j[i]<=d[i]+F(1,10**6) if i%2 else j[i]>=d[i]-F(1,10**6))
 out.append(dict(n=r['n'],U=u,T=r['T'],direct=list(map(str,d)),joint=list(map(str,j)),strict=[(d[i]-j[i] if i%2 else j[i]-d[i])>F(1,10**6) for i in range(6)]))
print(json.dumps(out,separators=(',',':')))
