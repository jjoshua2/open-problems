from fractions import Fraction as F
from math import comb,factorial
from itertools import product,combinations
from functools import lru_cache
from pathlib import Path
import json,base64,zlib,hashlib
D=Path(".")
oldrows=json.loads((D/'anchors.json').read_text())
geom=json.loads((D/'boundary_rows.json').read_text())
raw=zlib.decompress(base64.b64decode((D/'rows.json.zlib.base64').read_text()))
assert hashlib.sha256(raw).hexdigest()=="a8e5d19dd409e6c3abcf054121d255ae2018ad1bfdf699b5c2bd525b4459a876" and len(raw)==60135
OUT=json.loads(raw);key={(r["id"],F(r["T"])):r for r in OUT}
K0=F(-168572841109,352000000000);J=F(2,5)
def ceil(x):return -(-x.numerator//x.denominator)
def down(x,d):return F(x.numerator*d//x.denominator,d)
def up(x,d):return F(ceil(x*d),d)
def dn12(x):return down(x,10**12)
def up12(x):return up(x,10**12)
def rawlog(x,n):
 assert x>0;k=0
 while x<1:x*=2;k-=1
 while x>2:x/=2;k+=1
 def atanh(t):
  p=t;S=F(0)
  for j in range(n):S+=2*p/(2*j+1);p*=t*t
  return S,S+2*p/((2*n+1)*(1-t*t))
 a,b=atanh((x-1)/(x+1));c,d=atanh(F(1,3))
 return a+min(k*c,k*d),b+max(k*c,k*d)
@lru_cache(None)
def logI(x):
 a,b=rawlog(x,36);al,bh=rawlog(x,50);assert a<=al<=bh<=b
 return down(a,10**15),up(b,10**15)
def dimension(N,h):
 return comb(N,h)*comb(N-h,(N-h)//2)
RL=list(map(F,['1/16','1/8','1/4','1/2','3/4','1','3/2','2','4']))
@lru_cache(None)
def matching_dp(N,h,m,r):
 # Independent positive trace polynomial on disjoint rank1 singlet bonds.
 # Fixed hole/up counts; down follows from processed site number.
 a,b=r.numerator,r.denominator;nup=(N-h)//2
 P={(0,0):1};k=0
 # pair eigenbasis polynomial: z²+u²+d²+2zu+2zd+(1+r)ud
 for j in range(m):
  Q={};k+=2
  for (z,u),v in P.items():
   for dz,du,w in ((2,0,b),(0,2,b),(0,0,b),(1,1,2*b),(1,0,2*b),(0,1,a+b)):
    zz,uu=z+dz,u+du;dd=k-zz-uu
    if zz<=h and uu<=nup and dd<=nup:
     Q[zz,uu]=Q.get((zz,uu),0)+w*v
  P=Q
 for j in range(N-2*m):
  Q={};k+=1
  for (z,u),v in P.items():
   for dz,du in ((1,0),(0,1),(0,0)):
    zz,uu=z+dz,u+du;dd=k-zz-uu
    if zz<=h and uu<=nup and dd<=nup:Q[zz,uu]=Q.get((zz,uu),0)+v
  P=Q
 ans=F(P.get((h,nup),0),b**m);assert ans>0;return ans
def binomial_trace(N,h,m,r):
 # separate inclusion-exclusion projector trace check vs positive DP, all signs explicit
 n=N-h
 return sum(comb(m,j)*(r-1)**j*comb(N-2*j,h)*comb(n-2*j,n//2-j)for j in range(min(m,n//2)+1))
@lru_cache(None)
def matchlog(N,h,m,r):
 z=matching_dp(N,h,m,r);assert z==binomial_trace(N,h,m,r)
 return logI(z)[1]
# Small full local rank check using direct count of pair states with eigenvalues r,1.
for N in (4,6,8):
 for h in range(0,N+1,2):
  for m in range(N//2+1):
   for r in map(F,('1/4','1','3/2')):
    v=matching_dp(N,h,m,r);assert v==binomial_trace(N,h,m,r)
print('positive pair trace DP all small controls PASS',flush=True)
@lru_cache(None)
def expU(x):
 assert x>=0
 if x>=512:return F(1,2**512)
 z=down(x,10**8);s=0
 while z>1:z/=2;s+=1
 # Alternate polynomial Horner for even alternating Taylor40
 y=F(0)
 for k in range(40,-1,-1):y=y*z+F((-1)**k,factorial(k))
 assert 0<=y<=1;D=10**100;y=up(y,D)
 for i in range(s):y=up(y*y,D)
 # Independent tighter positive reciprocal expansion at actual x; no alternating tail needed.
 a=x;q=0
 while a>F(1,8):a/=2;q+=1
 v=sum(a**i/factorial(i)for i in range(65))
 ex=up(1/v,10**110)
 for _ in range(q):ex=up(ex*ex,10**110)
 assert ex<=y
 return y
def tail(N,h,U,K,t,s):
 n=N-h;dS=[]
 for m in range(n//2-s+1):
  spin=n//2-m;prev=comb(n,m-1)if m else 0
  d=comb(N,h)*(comb(n,m)-prev)
  assert d>0
  gap=K-4*J*m-U
  if gap<=0:return F(1)
  dS.append(d*expU(gap/t))
  if sum(dS)>=1:return F(1)
 return up12(sum(dS))
def moments(N,X,Y,h,U,K,t,ms):
 M=sum(ms);lnD=logI(F(dimension(N,h)))[1]
 baseline=max(F(0),(K-U-t*lnD)/(J*M))
 best=baseline;rb=F(1)
 for r in RL:
  low,hi=logI(r);assert J-t*hi/4>0
  z=sum(matchlog(N,h,m,r)for m in ms)/4
  num=K-U-t*z;den=J-t*low/4
  if num>0:
   x=num/(M*den)
   if x>best:best=x;rb=r
 return dn12(baseline),dn12(best),str(rb)
count=0;sg=tilt=resc=ag=st=sr=nt=0
for a in oldrows:
 id=a['id'];N,X,Y=a['N'],a['X'],a['Y'];h=N//8;n=N-h;U=F(a['globalU']);V=F(a['seed']);assert U<V
 K=N*K0;M=2*N-X-Y
 sites=list(product(range(X),range(Y)));bonds=[(u,v)for u,v in combinations(sites,2)if sum(abs(x-y)for x,y in zip(u,v))==1]
 groups=[[]for _ in range(4)]
 for u,v in bonds:
  k=0 if u[0]!=v[0] else 2;k+=u[k//2]%2
  groups[k].append((u,v))
 assert len(bonds)==M and all(len({u for e in g for u in e})==2*len(g)for g in groups)
 ms=list(map(len,groups));assert sum(ms)==M
 C=-F(16,5)*h-J*(F(M,2)+F(n,4))
 geomA=2*h-min(r+c for r in range(1,X+1)for c in range(1,Y+1)if r*c>=h)
 g=next(v for v in geom if v['id']==id);assert (F(g['C']),g['geom'])==(C,geomA)
 mult=sum(comb(N,h)*(comb(n,m)-(comb(n,m-1)if m else 0))for m in range(n//2+1));assert mult==dimension(N,h)
 ld=logI(F(dimension(N,h)))[1]
 for t in map(F,['.01','.025','.05','.075','.1','.125','.15','.2','.25','.3','.4','.5']):
  x=key[id,t]
  ob,op,orr=moments(N,X,Y,h,V,K,t,ms);nb,np,nrr=moments(N,X,Y,h,U,K,t,ms)
  ao=up12(min(F(geomA),(V-C+t*ld)/F(9,5)));an=up12(min(F(geomA),(U-C+t*ld)/F(9,5)))
  go=up12(V-C+t*ld);gn=up12(U-C+t*ld)
  assert (ob,nb,op,np,orr,nrr,ao,an,go,gn)==(F(x['D_lower_old']),F(x['D_lower_new']),F(x['singlet_old']),F(x['singlet_new']),x['r_old'],x['r_new'],F(x['A_old']),F(x['A_new']),F(x['joint_old']),F(x['joint_new']))
  sg+=np-op>=F(1,1000);tilt+=np-nb>=F(1,1000);resc+=op==0<np;ag+=ao-an>=F(1,1000)
  for j,(s,p,q)in enumerate(x['spin'],1):
   assert s==j and tail(N,h,V,K,t,s)==F(p)and tail(N,h,U,K,t,s)==F(q)
   st+=F(p)-F(q)>=F(1,1000);sr+=F(p)==1>F(q);nt+=1
  count+=1
 print(id,'literal parity cover',ms,'geom',geomA,'all thermal endpoints PASS',flush=True)
assert (count,sg,tilt,resc,ag,st,sr,nt)==(72,35,22,2,12,47,27,2436)
print('independent exact all72 mean/joint, 2436 spin tails, gains35/22/2/12/47/27 PASS')
