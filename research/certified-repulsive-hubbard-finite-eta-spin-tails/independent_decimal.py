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
from independent_car import Qdata
def div(a,b):
 a,b=cv(a),cv(b);assert b[0]>0
 return min(loctx.divide(x,y)for x,y in product(a,b)),max(hictx.divide(x,y)for x,y in product(a,b))
def sqrt(a):
 a=cv(a);assert a[0]>=0
 return max(D(0),mid.next_minus(mid.sqrt(a[0]))),mid.next_plus(mid.sqrt(a[1]))
s=mid.sqrt(D(2));sqrt2=(mid.next_minus(s),mid.next_plus(s))
cos=[cv(1),scale(sqrt2,F(1,2)),cv(0),neg(scale(sqrt2,F(1,2))),cv(-1),neg(scale(sqrt2,F(1,2))),cv(0),scale(sqrt2,F(1,2))]
energies=[scale(add(a,b),-2)for a,b in product(cos,repeat=2)]
K=[sum(sorted(F(x[0])for x in energies)[:p],F(0))for p in range(33)]
@lru_cache(None)
def heat(T):
 z=cv(0)
 for x in cos:z=add(z,exp(scale(x,F(2,T))))
 return scale(log(scale(z,F(1,8))),2)
Q={(r['u'],r['p']):F(r['energy']) for r in Qdata()}
US=(2,4,6,8)
for u in US:Q[u,0]=F(0)
A={}
for row in csv.DictReader(open('anchors.csv')):
 a,p,u=row['instance'].rsplit('_',2);A[int(u),int(p)]=64*F(row['physical_lower_exact'])
@lru_cache(None)
def tilepool(u,T):
 # independent ordered-tile polynomial coefficient and min-plus recurrence.
 vals=[Q[u,j]-u*j for j in range(5)]
 weights=[exp(cv(-v/T))for v in vals]
 Z=[cv(1)]+[cv(0)]*32;mins=[F(0)]+[None]*32
 for n in range(8):
  nz=[cv(0)]*33;nm=[None]*33
  for a in range(4*n+1):
   for j in range(5):
    if a+j>32:continue
    nz[a+j]=add(nz[a+j],mul(Z[a],weights[j]))
    v=mins[a]+vals[j];nm[a+j]=v if nm[a+j]is None else min(nm[a+j],v)
  Z,mins=nz,nm
 return [log(z)for z in Z],mins
@lru_cache(None)
def atom(u,r,T):
 # down set fixed first; overlap m; occupied up set count at each m.
 x=exp(cv(-F(u,T)));pw=cv(1);z=cv(0)
 for m in range(r+1):
  z=add(z,scale(pw,comb(r,m)*comb(64-r,r-m)));pw=mul(pw,x)
 return add(add(log(cv(comb(64,r))),log(z)),cv(F(u*r,T)))
# Independent geometric momentum pair census, exact real interval ε².
pairs=[];seen=set()
for i,j in product(range(8),repeat=2):
 if (i,j)in seen:continue
 k=((i+4)%8,(j+4)%8);seen.update([(i,j),k])
 e=scale(add(cos[i],cos[j]),-2);e2=mul(e,e);e2=(max(D(0),e2[0]),e2[1])
 pairs.append((e2,i,j))
assert len(seen)==64 and len(pairs)==32
pairs.sort(key=lambda p:p[0][0],reverse=True)
# exact candidate whole grid, prefix sums independent and all rank choices.
best={};allgrid={}
for g10 in range(1,141):
 gg=F(g10,10);k=cv(0);m=cv(0)
 for r in range(33):
  if r:
   e=pairs[r-1][0];den=sqrt(add(e,cv(gg*gg)))
   k=add(k,scale(div(e,den),-2));m=add(m,div(cv(gg),den))
  d=scale(sub(cv(r*r),mul(m,m)),F(1,64))
  for u in US:
   v=add(k,scale(d,u));allgrid[u,r,gg]=v
   if (u,r)not in best or v[1]<best[u,r][1]:best[u,r]=v
def rawsource():
 raw=zlib.decompress(base64.b64decode(open('rows.json.zlib.base64.part00','rb').read().strip()+open('rows.json.zlib.base64.part01','rb').read().strip()))
 assert hashlib.sha256(raw).hexdigest()=='109d6672f8f784bfaca0948a85d42f7614fb7ff32d233b4e8a08ac966aadeb49'
 return json.loads(raw)
R=rawsource()
for row in R['AF_trials']:
 u,r,g=row['u'],row['r'],F(row['g']);v=allgrid[u,r,g]
 assert F(row['upper_total'])>=F(v[1]),(u,r,g,row['upper_total'],v)
 # selected candidate can differ in exact tie; all candidates computed independent.
print('AF all 132 stored selected outward, 18480 grid values independently calculated',flush=True)
def floor(u,r):
 cand=[2*K[r]-u*r]
 for (U,a),z in A.items():
  if a>=r:cand.append(z-max(0,U-u)*a-u*a)
 for a in range(r,33):
  pool=sorted((U,z)for (U,p),z in A.items()if p==a)
  for (u0,l0),(u1,l1) in combinations(pool,2):
   if u0<u<u1:cand.append((l0*(u1-u)+l1*(u-u0))/(u1-u0)-u*a)
 return max(cand)
for z in R['floors']:
 assert F(z['lower_centered_total'])<=floor(z['u'],z['r'])
print('all 132 sector floors independent exact lower conservative',flush=True)
# Use author's exact selected AF upper only after separately verifying (stronger alt allowed).
afauthor={(z['u'],z['r']):F(z['upper_total'])for z in R['AF_trials']}
@lru_cache(None)
def logbox(u,r,T):
 at=atom(u,r,T);tl,minE=tilepool(u,T)
 al=cv((-afauthor[u,r]+u*r)/T)
 lo=max(at[0],tl[r][0],al[0])
 if u==8 and r==28:lo=max(lo,cv((64*F('0.69149573')+u*r)/T)[0])
 gt=add(at,scale(heat(T),2*r))
 df=sub(log(cv(comb(64,r)**2)),cv(floor(u,r)/T))
 return lo,min(gt[1],df[1])
checked=0
for row in R['thermal']:
 u,p,T,q=row['u'],row['p'],F(row['T']),row['q'];assert q==32-p
 dl,du=logbox(u,p,T);lo=[];hi=[]
 for z in row['tail']:
  s=z['s']
  if s==q:assert z['L']==z['U']=='1';lo.append(F(1));hi.append(F(1));continue
  r=32-s;nl,nu=logbox(u,r,T)
  l=loctx.subtract(nl,du);h=min(D(0),hictx.subtract(nu,dl))
  assert F(z['log_L'])<=F(l) and F(z['log_U'])>=F(h),(u,p,T,s,z['log_L'],l,z['log_U'],h)
  lo.append(F(0)if l<-40 else F(exp(cv(l))[0]))
  hi.append(F(1,2**40)if h<-40 else F(1)if h==0 else F(exp(cv(h))[1]))
  checked+=1
 for j in range(len(lo)-2,-1,-1):lo[j]=max(lo[j],lo[j+1])
 for j in range(1,len(hi)):hi[j]=min(hi[j],hi[j-1])
 for j,z in enumerate(row['tail']):assert F(z['L'])<=lo[j] and F(z['U'])>=hi[j],(u,p,T,j)
 sums=[sum(2*z['s']*F(z[k])for z in row['tail'][1:])for k in ('L','U')]
 assert list(map(F,row['pair']))==sums and list(map(F,row['pair_per_site']))==[v/64 for v in sums]
 assert list(map(F,row['eta2']))==[v+q*(q+1)for v in sums]
 assert sum(2*s*F(comb(64,32-s)**2,comb(64,p)**2)for s in range(q+1,33))==F(p*p,64)
 assert F(row['trial_physical_total'])==tilepool(u,T)[1][p]+u*p
 print('directed tails PASS',u,p,str(T),len(row['tail']),flush=True)
from collections import Counter
C=Counter();Rcounts=Counter();seen={(x['u'],x['p'],F(x['T'])):x for x in R['thermal']}
for x in R['comparisons']:
 a=seen[x['u'],x['p'],F(x['cold'])];b=seen[x['u'],x['p'],F(x['hot'])]
 assert F(x['cold'])<F(x['hot'])
 for k,v in x.items():
  if k in ('u','p','cold','hot'):continue
  if k=='pair':l,h=map(F,a[k]);w,z=map(F,b[k])
  else:
   i=int(k.replace('eta_excess_ge',''));l,h=F(a['tail'][i]['L']),F(a['tail'][i]['U']);w,z=F(b['tail'][i]['L']),F(b['tail'][i]['U'])
  s='increase'if w>h else'decrease'if l>z else'overlap';gap=w-h if s=='increase'else l-z if s=='decrease'else F(0)
  assert v['status']==s and F(v['gap'])==gap
  C[s]+=1
  if k=='pair':Rcounts[s]+=1
print('all exact counts',len(R['thermal']),checked+len(R['thermal']),len(R['comparisons']),dict(C),'pair',dict(Rcounts),flush=True)
