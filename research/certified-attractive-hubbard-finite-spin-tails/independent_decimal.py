from decimal import Decimal as D, Context, ROUND_FLOOR,ROUND_CEILING,ROUND_HALF_EVEN
from fractions import Fraction as F
from math import comb
from itertools import product,combinations
from functools import lru_cache
import json,csv,zlib,base64,hashlib
loctx=Context(prec=80,rounding=ROUND_FLOOR);hictx=Context(prec=80,rounding=ROUND_CEILING);mid=Context(prec=80,rounding=ROUND_HALF_EVEN)
def cv(x):
 if isinstance(x,tuple):return x
 if isinstance(x,F):return(loctx.divide(D(x.numerator),D(x.denominator)),hictx.divide(D(x.numerator),D(x.denominator)))
 return D(x),D(x)
def add(a,b):
 a,b=cv(a),cv(b);return loctx.add(a[0],b[0]),hictx.add(a[1],b[1])
def neg(a):a=cv(a);return a[1].copy_negate(),a[0].copy_negate()
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 a,b=cv(a),cv(b)
 return min(loctx.multiply(x,y)for x,y in product(a,b)),max(hictx.multiply(x,y)for x,y in product(a,b))
def exp(a):
 a=cv(a)
 return mid.next_minus(mid.exp(a[0])),mid.next_plus(mid.exp(a[1]))
def log(a):
 a=cv(a);assert a[0]>0
 return mid.next_minus(mid.ln(a[0])),mid.next_plus(mid.ln(a[1]))
def scale(a,b):return mul(a,F(b))
s=mid.sqrt(D(2));sqrt2=(mid.next_minus(s),mid.next_plus(s))
cos=[cv(1),scale(sqrt2,F(1,2)),cv(0),neg(scale(sqrt2,F(1,2))),cv(-1),neg(scale(sqrt2,F(1,2))),cv(0),scale(sqrt2,F(1,2))]
energies=[scale(add(a,b),-2) for a,b in product(cos,repeat=2)]
K=[sum(sorted(F(x[0])for x in energies)[:p],F(0))for p in range(65)]
@lru_cache(None)
def heat(T):
 # independent exact separable torus factorization: diagonal square of 1D average.
 z=cv(0)
 for x in cos:z=add(z,exp(scale(x,F(2,T))))
 return scale(log(scale(z,F(1,8))),2)
@lru_cache(None)
def powers(u,T):
 x=exp(cv(-F(u,T)));a=[cv(1)]
 for k in range(64):a.append(mul(a[-1],x))
 return a
def atom(u,p,s,T):
 # Count by down set first and k missing paired down electrons. Centered exponent prefactor e^{-u s/T}.
 a,b=p+s,p-s;P=powers(u,T);z=cv(0)
 for k in range(min(b,64-a)+1):
  c=comb(b,k)*comb(64-b,a-b+k)
  z=add(z,scale(P[k],c))
 return sub(add(log(cv(comb(64,b))),log(z)),cv(F(u*s,T)))
def raw_source():
 raw=zlib.decompress(base64.b64decode(open('rows.json.zlib.base64','rb').read()))
 assert hashlib.sha256(raw).hexdigest()=='125b17f500af02041124d4a9d1ccfb61a3b5db915d5184d686adcb993fa2d984'
 return json.loads(raw)
R=raw_source()
A={}
for row in csv.reader(open('anchors.csv')):
 a,p,u=row[0].rsplit('_',2);A[int(u),32-int(p)]=F(row[1])
U={(x['u'],x['p']):F(x['E'])for x in json.load(open('tile_witnesses.json'))}
checked=0
for r in R['thermal']:
 u,p,T=r['u'],r['p'],F(r['T']);uc=(32-p)*U[u,3]+(p-24)*U[u,4]
 assert F(r['ground_centered_U'])==uc/64 and F(r['ground_physical_U'])==(uc-u*p)/64
 bas=atom(u,p,0,T);hc=scale(heat(T),2*p)
 low=[];high=[]
 for z in r['tail']:
  s=z['s'];assert s==len(low)
  if s==0:
   assert z['L']==z['U']=='1';low.append(F(1));high.append(F(1));continue
  a,b=p+s,p-s
  # independent count identity at beta0 both ranks and exact binomial trace.
  assert sum(comb(b,k)*comb(64-b,a-b+k)for k in range(min(b,64-a)+1))==comb(64,a)
  dim=comb(64,a)*comb(64,b)
  # rep anchors lower using SU2+PH transfer to physical target, exact total offset.
  floor=max([K[a]+K[b]+u*s]+[64*v+u*k for (w,k),v in A.items()if w==u and k<=s])
  delta=sub(atom(u,p,s,T),bas)
  LL=sub(delta,hc);UA=add(delta,hc)
  UG=add(log(cv(dim)),cv((uc-floor)/T))
  # Author stored raw lower/upper logs must be conservative relative to precise independent
  # nominal expressions. floor K from decimal outward sqrt2, negligible (<1e-70).
  l=LL[0];h=min(D(0),UA[1],UG[1])
  assert F(z['log_L'])<=F(l) and F(z['log_U'])>=F(h),(u,p,T,s,z['log_L'],l,z['log_U'],h)
  low.append(F(exp(cv(l))[0]));high.append(F(exp(cv(h))[1])if h<0 else F(1))
  checked+=1
 for i in range(p-1,-1,-1):low[i]=max(low[i],low[i+1])
 for i in range(1,p+1):high[i]=min(high[i],high[i-1])
 for i,z in enumerate(r['tail']):
  assert F(z['L'])<=low[i] and F(z['U'])>=high[i],(u,p,T,i)
 # literal exact recorded endpoints, independent same-rank sector count.
 assert sum(2*s*F(comb(64,p+s)*comb(64,p-s),comb(64,p)**2)for s in range(1,p+1))==F(p)-F(p*p,64)
 assert list(map(F,r['S2']))==[sum(2*s*F(r['tail'][s][k])for s in range(1,p+1))for k in ('L','U')]
 print('all directed tails PASS',u,p,str(T),len(r['tail']),flush=True)
from collections import Counter
counts={k:Counter()for k in ('S2','Sge4','Sge7','Sge10','Sge18')}
seen={}
for r in R['thermal']:seen[r['u'],r['p'],F(r['T'])]=r
for x in R['comparisons']:
 a=seen[x['u'],x['p'],F(x['cold'])];b=seen[x['u'],x['p'],F(x['hot'])]
 assert F(x['cold'])<F(x['hot'])
 for k in counts:
  if k=='S2':l,h=map(F,a[k]);v,w=map(F,b[k])
  else:
   s=int(k[3:]);l,h=F(a['tail'][s]['L']),F(a['tail'][s]['U']);v,w=F(b['tail'][s]['L']),F(b['tail'][s]['U'])
  status='increase'if v>h else 'decrease'if l>w else 'overlap'
  gap=v-h if status=='increase'else l-w if status=='decrease'else F(0)
  assert x[k]['status']==status and F(x[k]['gap'])==gap
  counts[k][status]+=1
print('independent exact counts',len(R['thermal']),checked+len(R['thermal']),len(R['comparisons']),{k:dict(v)for k,v in counts.items()})
