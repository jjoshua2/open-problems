from fractions import Fraction as F
from math import isqrt,factorial,comb
from itertools import product
from collections import defaultdict
from functools import lru_cache
import json
PI=F('3.141592653589793238462643383279');PU=PI+F(1,10**30)
S=10**12
def up(x,scale=S): return F(-((-x.numerator*scale)//x.denominator),scale)
def atan(x,n):
 a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=atan(F(1,2),60);c,e=atan(F(1,3),60);assert PI<4*(a+c)<=4*(b+e)<PU
def cube_hi(x):
 n=x.numerator*S**3//x.denominator;l,h=0,1
 while h**3<=n:h*=2
 while h-l>1:
  m=(l+h)//2
  if m**3<=n:l=m
  else:h=m
 return F(h,S)
def exp_hi(x):
 assert x>=0
 s=0
 while x>1:x/=2;s+=1
 term=F(1);a=term
 for j in range(1,25):term*=x/j;a+=term
 a=up(a+term*x/25/(1-x/26),10**30)
 for _ in range(s):a=up(a*a,10**30)
 return a
def C(sig):
 rt=F(isqrt(PI.numerator*10**30//PI.denominator),10**15);assert rt>0 and rt*rt<PI
 return up(1/(2*sig*rt)+3*sig*sig/2)
def mul(lat):return {'sc':1,'bcc':2,'fcc':4}[lat]
def inj(lat,N,R):
 return R**6 < {'sc':F(1,4),'bcc':F(3,16),'fcc':F(1,8)}[lat]**3*(4*PI*N*mul(lat)/3)**2
def q2unit(lat,N):return cube_hi(36*PU**4/(mul(lat)*N)**2)
def clow(lat,N,R):
 x=q2unit(lat,N)*R*R/3 # (2 π R/(sqrt(3)L))²
 # below pi² because R<L/2. cos decreases, alternating sum through j=11 lower.
 assert 0<x<PI*PI
 c=sum((-1)**j*x**j/factorial(2*j) for j in range(12))
 l=-up(-(1+c)/2,10**20)
 assert 0<l<=1
 return l
def allowed(lat,k):
 x,y,z=k
 return lat=='sc' or (lat=='bcc' and (x+y+z)%2==0) or (lat=='fcc' and (x-y)%2==(x-z)%2==0)
def make_powers(maxm):
 # Direct multinomial expansion. Absolute sorted coordinates suffice by symmetry.
 fac=[factorial(i) for i in range(maxm+1)]
 out={}
 for m in range(1,maxm+1):
  B={lat:{} for lat in ('sc','bcc','fcc')};p0=None;total=0
  for x in range(m+1):
   for y in range(min(x,m-x)+1):
    for z in range(min(y,m-x-y)+1):
     k=(x,y,z);q=m-x-y-z;v=0
     for a in range(q//2+1):
      for b in range((q-2*a)//2+1):
       for c in range((q-2*a-2*b)//2+1):
        n=q-2*(a+b+c)
        v+=fac[m]//(fac[n]*fac[x+a]*fac[a]*fac[y+b]*fac[b]*fac[z+c]*fac[c])*6**n
     if k==(0,0,0):p0=v
     j=x*x+y*y+z*z
     # independent phase coset sum in doubled-cell coordinates.
     from collections import Counter
     multiplicity=6
     for nc in Counter(k).values():multiplicity//=factorial(nc)
     total+=multiplicity*2**sum(t!=0 for t in k)*v
     if j:
      for lat,cosets in [('sc',[(0,0,0)]),('bcc',[(0,0,0),(1,1,1)]),('fcc',[(0,0,0),(1,1,0),(1,0,1),(0,1,1)])]:
       phase=sum((-1)**sum(a*b for a,b in zip(k,s)) for s in cosets)
       assert phase in (0,len(cosets))
       if phase:B[lat][j]=max(B[lat].get(j,0),v)
  assert total==12**m
  for lat in B:out[m,lat]=(p0,B[lat])
 return out
from pathlib import Path
J=json.loads(Path('proposals.json').read_text())
D={'anchors':[{'id':a,'c':c} for a,c in J['a']], 'proposals':[], 'previous':[(J['a'][i][0],r,m,'old',v) for i,r,m,v in J['o']]}
for i,R,M,K,m,sig,k in J['p']:
    id=J['a'][i][0];lat,N=id.split('/')[1].split('_')[:2]
    D['proposals'].append(dict(id=id,lat=lat,N=int(N),R=R,M=M,K=K,m=m,sig=sig,kind='old-grid' if k==0 else 'new-radius-or-threshold'))

powers=make_powers(max(r['m'] for r in D['proposals']))
@lru_cache(None)
def gC(lat,N,m,sig):
 p0,B=powers[m,lat];q2=q2unit(lat,N)
 gamma=F(0);star=0
 for j,coef in B.items():
  z=2*F(coef,p0)**2*q2*j/3*exp_hi(sig*sig*q2*j)
  if z>gamma:gamma=z;star=j
 return F(p0,12**m),up(gamma),C(sig),len(B),star
A={r['id']:r for r in D['anchors']}
old={(a,F(b),F(c)):F(e) for a,b,c,k,e in D['previous']}
rows=[]
for r in D['proposals']:
 id,lat,N,R,M,K,m,sig=(r['id'],r['lat'],r['N'],F(r['R']),F(r['M']),r['K'],r['m'],F(r['sig']))
 assert inj(lat,N,R) and K<=N and K==-((-M*R**3)//1)
 mean=R**3;I0,g,Cost,ns,star=gC(lat,N,m,sig)
 I=up(N*mul(lat)*I0/(clow(lat,N,R)**m*mean))
 delta=Cost-F(A[id]['c']);assert delta>=0
 v=up(g*delta)
 ratio=F(K)/mean
 cap=F(1) if ratio<=I else up(v/(v+(ratio/I-1)**2))
 baseline=min(1/ratio,old.get((id,R,M),F(1)))
 rows.append(dict(id=id,R=str(R),M=str(M),K=K,m=m,sigma=str(sig),I_upper=str(I),gamma=str(g),C_upper=str(Cost),var_rel=str(v),bound=str(cap),baseline=str(baseline),strict=cap<baseline,prior=(id,R,M) in old,kind=r['kind'],mode_shells=ns,winning_shell=star))
import hashlib
assert hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()=='691d946016e066a4ee1d8c0fbb4ed4674693539a89058d3986d0f3a70982c923'
expected=[]
for j in range(1,9):expected+=json.loads(Path(f'rows{j}.json').read_text())
assert expected==rows and sum(r['strict']for r in rows)==743
print('743 exact strict rows PASS',sum(r['prior'] for r in rows),'prior certified improvements','691d946016e066a4ee1d8c0fbb4ed4674693539a89058d3986d0f3a70982c923')
