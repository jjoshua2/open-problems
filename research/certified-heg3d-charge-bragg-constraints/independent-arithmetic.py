from fractions import Fraction as F
from pathlib import Path
from math import isqrt
from functools import lru_cache
from itertools import product
from collections import Counter
import json,hashlib,sys
P=Path(sys.argv[1]);S=10**20
def roundlo(x):return F(x.numerator*S//x.denominator,S)
def roundup(x):return -roundlo(-x)
def root(x,k):
 assert x>=0;lo=0;hi=1
 while F(hi,S)**k<x:hi*=2
 while hi-lo>1:
  m=(lo+hi)//2
  if F(m,S)**k<=x:lo=m
  else:hi=m
 return F(lo,S),F(hi,S)
def sqrtu(x):return root(x,2)[1]
def at(d,m):
 q=sum(F((-1)**j,(2*j+1)*d**(2*j+1))for j in range(m))
 e=F((-1)**m,(2*m+1)*d**(2*m+1));return min(q,q+e),max(q,q+e)
a,b=at(5,50);c,d=at(239,24);pl=roundlo(16*a-4*d);ph=roundup(16*b-4*c)
kfl=root(9*pl/4,3)[0];kfh=root(9*ph/4,3)[1]
tl=F(3,10)*kfl**2;th=F(3,10)*kfh**2;xl=3*kfl/(4*ph);curve=F(10,9)*tl
L=F('0.50115');U=F('0.61619')
def char(z):
 assert 0<=z<=30;term=F(1);s=term
 for j in range(1,65):
  term *= -z*z/F(2*j*(2*j+3));s+=term
 # even j=64, next negative
 nxt=term*(-z*z)/F(130*133);return s+nxt,s
def abs2(a,b):
 return F(0) if a<=0<=b else min(a*a,b*b)
sm=json.load(open(P/'signed_smear.json'))
def cs(z):
 a=b=F(0)
 for r,w in zip(map(F,sm['radii']),map(F,sm['weights'])):
  c,d=char(z*r);a+=min(c*w,d*w);b+=max(c*w,d*w)
 return a,b
def slack(r):
 u=min(th-r*xl,U+(1-r)*F(9,10) if r<=1 else r*U+(1-r)*tl)
 e=u+F(9,10)*r-tl
 if r<1:e=min(e,(u-r*L)/(1-r)-tl)
 return u,e
def thermo(r,k):
 up,e=slack(r);x=min(F(1),sqrtu(e/curve));s=k/kfl
 R=min(F(1),3*s/4-s**3/16) if s<2 else F(1)
 dd=2*x;cc=sqrtu(R*x)
 if k>2*kfh:
  dd=min(x,2*sqrtu(e/(k*k/8-kfh*kfh/2)))
  cc=min(cc,sqrtu(R*e/(k*(k-2*kfh)/2)))
 kin=min(F(1),(dd+2*cc)**2)
 b=abs2(*char(k));g=abs2(*cs(k))
 f=min(F(1),(up+F(9,10)*r-tl)*k*k/(3*r*b)) if b else F(1)
 if r<=1:gap=up-r*L-(1-r)*tl;den=3*r*g
 else:gap=up-L+F(9,10)*(r-1);den=3*(g+(r-1)*b)
 carb=min(F(1),gap*k*k/den) if den else F(1)
 return kin,f,carb,min(kin,f,carb)
t=json.load(open(P/'results.json'));stats=Counter()
for row in t['rows']:
 r,k=F(row['rs']),F(row['kappa']);z=thermo(r,k)
 for key,x in zip(('kinetic','elementary_Fourier','CAR_Fourier','best'),z):
  assert x<=F(row[key]),(row['rs'],row['kappa'],key,float(x),row[key])
 stats['thermo']+=1
for row in t['uniform']:
 r=F(row['rs']);_,e=slack(r);x=min(F(1),sqrtu(e/curve));b=min(F(1),(2*x+2*sqrtu(x))**2);assert b<=F(row['all_q_B_upper']);stats['uniform']+=1
assert (th-xl-L)/curve<F(3,25)
@lru_cache(None)
def geom(N):
 # Enumerate spheres via all triples in cube ±9, exact multiplicities, independently using shell counts.
 shell=Counter(x*x+y*y+z*z for x,y,z in product(range(-9,10),repeat=3));ss=sorted(n for n,c in shell.items() for _ in range(2*c));assert ss[2*N-1]<100
 edge=ss[N-1];assert ss[N]>edge
 occ={(x,y,z)for x,y,z in product(range(-9,10),repeat=3)if x*x+y*y+z*z<=edge};assert 2*len(occ)==N
 ll=root(4*pl*N/3,3)[0];lh=root(4*ph*N/3,3)[1];kl=2*pl/lh;kh=2*ph/ll
 # Ordered exchange differences rather than unordered pair twice.
 ex=sum(F(1,sum((a-b)**2 for a,b in zip(i,j)))for i in occ for j in occ if i!=j)
 coe=F(283,200)/lh+ex/(N*ph*lh)
 prefix=[0]
 for m in ss[:2*N]:prefix.append(prefix[-1]+m)
 C=min(kl**2/2*N*(prefix[N+m]+prefix[N-m]-2*prefix[N])/m**2 for m in range(1,N+1))
 return kl,kh,edge,occ,coe,C
@lru_cache(None)
def wave(N,q):
 kl,kh,ef,P,coe,C=geom(N)
 # q magnitude interval, exact shift set union:
 s2=sum(x*x for x in q);lo,hi=root(F(s2),2);Klo=roundlo(kl*lo);Khi=roundup(kh*hi)
 plus={tuple(a+b for a,b in zip(i,q))for i in P};minus={tuple(a-b for a,b in zip(i,q))for i in P}
 outplus=plus-P;outminus=minus-P;assert len(outplus)==len(outminus)>0
 R=F(2*len(outplus),N);d=kl**2/2*(min(sum(x*x for x in a)for a in outplus|outminus)-ef)
 both=not (plus&P)
 dd=Klo**2/8-kh**2/2*ef
 a,b=char(Klo);err=F(3,8)*(Khi-Klo);g=abs2(a-err,b+err)
 return Klo,Khi,R,d,both,dd,g
finite=json.load(open(P/'finite_results.json'));sources=json.load(open(P/'finite_source_manifest.json'));src={}
for r in sources:
 raw=(P/'finite_source'/r['file']).read_bytes();h=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\x00'+raw).hexdigest();j=json.loads(raw,parse_float=F);p=j['params'];N=j['n_sites'];assert h==r['sha']==r['current'] and j['instance_id']==r['id'] and j['lattice']=='sc' and j['boundary']=='P'and p['twist']=='Gamma'and p['N_up']==p['N_dn']==N//2;src[r['id']]=(N,F(p['rs']),h)
for row in finite['uniform']:
 N,r,h=src[row['id']];assert h==row['sha']
 _,_,_,_,coe,C=geom(N);e=r*(F(9,10)-coe);x=min(F(1),sqrtu(e/C))
 assert x<=F(row['excitation_frac_upper']) and e<=F(row['deltaT_scaled_upper']) and C>=F(row['curvature_lower'])
 uni=min(F(1),(2*x+sqrtu(x)+sqrtu(x+F(1,N)))**2);assert uni<=F(row['all_q_B_upper']);stats['finite_uniform']+=1
for row in finite['rows']:
 N,r,h=src[row['id']];assert h==row['sha']
 _,_,_,_,coe,C=geom(N);e=r*(F(9,10)-coe);x=min(F(1),sqrtu(e/C))
 lo,hi,R,d,empty,dd,g=wave(N,tuple(row['m']))
 assert lo>=F(row['kappa_lo'])and hi<=F(row['kappa_hi']) and R==F(row['rank']) and d>=F(row['cost_gap_lower']) and empty==row['PP_zero']
 f=min(x,e/d);cross=sqrtu(R*f)+sqrtu(R*(f+F(1,N)));diag=x if empty else 2*x
 if empty and dd>0:diag=min(diag,sqrtu(e/dd)+sqrtu(e/dd+F(1,N)))
 k=min(F(1),(diag+cross)**2)
 f=min(F(1),e*hi**2/(3*r*g)) if g else F(1)
 assert k<=F(row['kinetic']) and f<=F(row['Fourier']) and min(k,f)<=F(row['best']),(row['id'],row['m'],float(k),row['kinetic'],float(f),row['Fourier'])
 stats['finite']+=1;stats['kinwins']+=F(row['kinetic'])<F(row['Fourier']);stats['nontrivial']+=F(row['best'])<1
print('INDEPENDENT RATIONAL CHARGE AUDIT PASS',dict(stats),'N geometry',sorted(set(n for n,r,h in src.values())),flush=True)
