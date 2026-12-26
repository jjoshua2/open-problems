from fractions import Fraction as F
from math import isqrt,ceil
from functools import lru_cache
from bisect import bisect_left
from collections import Counter
import gzip,base64,json,hashlib
from pathlib import Path
prior=base64.b64decode(Path('prior.b64').read_text())
assert hashlib.sha256(prior).hexdigest()=='aa6ea69d4c4e4d0ca8f78da35a6bde508bd135552540df9469885bce74a94a6f'
prev=json.loads(gzip.decompress(prior));D=json.load(open('anchors.json'));source=json.load(open('source.json'))
pmap={r['id']:r for r in prev['uniform']}
assert len(D)==34 and len({r['id']for r in D})==34
assert {r['id']for r in D}=={r['id']for r in prev['uniform']if F(r['rs'])<=2}
smap={r['id']:r for r in source}
for r in D:
 x=pmap[r['id']];assert (r['N'],r['dim'],F(r['rs']),F(r['slack']))==(x['N'],x['dim'],F(x['rs']),F(x['slack']))
 s=smap[r['id']];lat,p,b=s['attrs'];assert s['pin']==s['live']==r['sha'] and s['ok'] and p['N_up']==p['N_dn']==r['N']//2 and p['twist']=='Gamma' and b=='P' and lat==('square'if r['dim']==2 else 'sc')and F(str(p['rs']))==F(r['rs'])
 # Weighted-q rows all share same audited kinetic-excess slack.
 assert all(F(q['slack'])==F(r['slack'])for q in prev['rows']if q['id']==r['id'])
print('34 actual prior slack and source rows exact, complete selection',flush=True)
def atan(q,n):
 term=q;s=F(0)
 for j in range(n):
  s+=term/(2*j+1);term*=-q*q
 t=s+term/(2*n+1)
 return min(s,t),max(s,t)
def pi_bounds(a,b):
 x,y=atan(F(1,5),a);u,v=atan(F(1,239),b);return 16*x-4*v,16*y-4*u
PL,PH=pi_bounds(32,16);p1,p2=pi_bounds(50,24);assert PL<=p1<p2<=PH
def root3floor(n):
 lo,hi=0,1
 while hi**3<=n:hi*=2
 while hi-lo>1:
  m=(lo+hi)//2
  if m**3<=n:lo=m
  else:hi=m
 return lo
def cb(x,M=10**18):
 n=root3floor(x.numerator*M**3//x.denominator);a,b=F(n,M),F(n+1,M)
 assert a**3<=x<b**3
 return a,b
def sqlo(x,M=10**18):return F(isqrt(x.numerator*M*M//x.denominator),M)
k0,k1=cb(9*PL/4)[0],cb(9*PH/4)[1];Tlo=3*k0*k0/10;Thi=3*k1*k1/10;Xlo=3*k0/(4*PH)
def eub(d,r):
 if d==2:return r*(F(8749,7875)-4*sqlo(F(2))/(3*PH))
 hf=Thi-r*Xlo
 tr=F(61619,100000)*r+(1-r)*Tlo if r>=1 else F(61619,100000)+F(9,10)*(1-r)
 v=min(hf,tr);e=v+F(9,10)*r-Tlo
 if r<1:e=min(e,(v-r*F(10023,20000))/(1-r)-Tlo)
 return e
@lru_cache(None)
def spec(d,k,signed=False):
 # Independent shell count convolution of one-axis squared norm frequencies.
 R=1
 while True:
  axis={j*j:(2 if signed and j else 1)for j in range(R+1)}
  c={0:1}
  for i in range(d):
   z=Counter()
   for p,a in c.items():
    for q,b in axis.items():z[p+q]+=a*b
   c=z
  q=[]
  for a,n in sorted(c.items()):
   if a>R*R:break
   q.extend([a]*min(n,k-len(q)))
   if len(q)==k:break
  if len(q)==k:break
  R*=2
 S=[0]
 for a in q:S.append(S[-1]+a)
 assert q[0]==0 and (len(q)==1 or q[1]>0)
 # direct small cube enumeration stress, independent of convolution.
 if k<=150:
  from itertools import product
  z=range(-R,R+1)if signed else range(R+1)
  brute=sorted(sum(i*i for i in x)for x in product(z,repeat=d))[:k];assert brute==q
 return tuple(q),tuple(S)
def alpha(d,mu,periodic=False):
 if d==2:return 2*PL/mu if periodic else PL/(2*mu)
 ell=cb(4*PH*mu/3)[1]
 return (2 if periodic else F(1,2))*PL**2/ell**2
def ceilgrid(x,m=10**12):return F(ceil(x*m),m)
def solve(d,mu,budget,ns,m):
 q,S=spec(d,ns);ix=min(ns-1,int(mu/2));hmax=2*q[min(ns-1,3*ix+3)]
 cand=range(hmax+1)if ns<300 else sorted({0,hmax,2*q[ix],*(hmax*j//96 for j in range(97)),*(2*q[i]for i in range(max(0,ix-8),min(ns,ix+9)))})
 q2=[2*x for x in q];inc=[q[i]+q[i+m]for i in range(ns-m)]
 best=F(1);bh=bc=None
 if ns>=300:assert bisect_left(q2,hmax)+2*mu<ns
 for h in cand:
  j=bisect_left(q2,h);g=2*S[j]-h*j
  t=bisect_left(inc,h)
  cost=2*(S[t]+S[t+m])-h*(2*t+m)-2*g
  if ns<300:assert cost==min(2*(S[i]+S[i+m])-h*(2*i+m)-2*g for i in range(ns-m+1))
  # Prove exact discrete convex minimum from neighboring increments as independent guard.
  assert t==0 or inc[t-1]<h
  assert t==ns-m or inc[t]>=h
  if cost<=0:continue
  slack=2*budget-h*mu-2*g;assert slack>=0
  value=slack/cost
  if value<best:best,bh,bc=value,h,cost
 return best,bh,bc
finite=json.load(open('finite_rows.json'));tdl=json.load(open('TDL_rows.json'));asym=json.load(open('asymptotic_rows.json'));fd={r['id']:r for r in D}
for r in finite+tdl:
 d=r['dim'];mu=F(r['mu']);rs=F(r['rs']);m=ceil(mu*F(r['eps']));assert m==r['m']
 if r['scope']=='finite':
  a=fd[r['id']];N=a['N'];q,S=spec(d,N//2+1,True);assert q[N//2-1]<q[N//2]
  assert mu==F(N,2**d)
  if m>N//2:assert r['status']=='impossible_count_not_claimed';continue
  ns=N//2;budget=F(2*S[N//2],2**d)+F(a['slack'])*mu/alpha(d,N,True)
 else:
  ns=8*int(mu);budget=((F(1,2)if d==2 else Thi)+eub(d,rs))*mu/alpha(d,mu)
 b,h,c=solve(d,mu,budget,ns,m)
 mark=min(F(1),mu/m);cap=min(mark,ceilgrid(b))
 assert (F(r['markov']),F(r['cap']),r['h2'],r['cost2'],r['strict'])==(mark,cap,h,c,cap<mark),r
a3=5*Tlo/(9*(sqlo(F(2))+F(1,10**18)))
for r in asym:
 e=eub(r['dim'],F(r['rs']));c=F(1,2)if r['dim']==2 else a3
 cap=min(F(1),ceilgrid(e/(c*F(r['eps'])**2)))
 assert (F(r['e_upper']),F(r['cost_lower']),F(r['cap']),r['strict'])==(ceilgrid(e),-ceilgrid(-c),cap,cap<1)
print('All finite',len(finite),'strict',sum(r.get('strict',False)for r in finite),'winning IDs',len({r['id']for r in finite if r.get('strict')}),flush=True)
print('All TDL',len(tdl),'strict',sum(r['strict']for r in tdl),'dilute nonwins',sum(F(r['rs'])>=30 and not r['strict']for r in tdl),flush=True)
print('All asymptotic',len(asym),'strict',sum(r['strict']for r in asym),'a3 conservative',str(-ceilgrid(-a3)),flush=True)
print('PASS alternate shell convolution, integer cube root, literal finite convex event minima, all492 exact rows')
