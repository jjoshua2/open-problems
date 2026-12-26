from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json,hashlib
from functools import lru_cache
G=10**55
def dn(x,n=G):return F(x.numerator*n//x.denominator,n)
def up(x,n=G):return -dn(-x,n)
def I(x):return (F(x),F(x))
def add(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def mul(a,b):
 q=[x*y for x in a for y in b];return dn(min(q)),up(max(q))
def scale(a,x):return (dn(min(x*a[0],x*a[1])),up(max(x*a[0],x*a[1])))
def inv(a):
 assert a[0]>0;return dn(1/a[1]),up(1/a[0])
def sqrtI(a):
 assert a[0]>=0;l=isqrt(a[0].numerator*G*G//a[0].denominator);h=isqrt(a[1].numerator*G*G//a[1].denominator)+1;return F(l,G),F(h,G)
@lru_cache(None)
def exp_interval(x):
 # exact rational input, positive Taylor at scaled t<=1, invert for negative.
 neg=x<0;x=abs(x);k=0
 while x>1:x/=2;k+=1
 s=sum(x**j/factorial(j)for j in range(74));t=x**74/factorial(74)/(1-x/75)
 l,h=dn(s),up(s+t)
 for j in range(k):l,h=dn(l*l),up(h*h)
 return inv((l,h))if neg else(l,h)
def atan(x,n):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1)for j in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,2),100);c,d=atan(F(1,3),70);PI=(dn(4*(a+c)),up(4*(b+d)))
@lru_cache(None)
def boys(t):
 assert 0<=t<40
 # exact alternating integrated Taylor; use directed fixed-grid recurrence per magnitude, term_n=t^n/(n!(2n+1)).
 term=(F(1),F(1));s=term
 for n in range(1,161):
  term=scale(term,t*F(2*n-1,n*(2*n+1)));s=add(s,scale(term,(-1)**n))
 nextt=scale(term,t*F(321,161*323))[1];assert t*F(321,161*323)<1
 return dn(s[0]-nextt),s[1]
@lru_cache(None)
def potential(alpha,d2):
 assert alpha>0 and d2>=0
 # 2 sqrt(alpha/pi) F0(alpha*d²)
 return scale(mul(sqrtI(scale(inv(PI),alpha)),boys(alpha*d2)),2)
def pars(p,R):
 a,b,c,d,e=p;return [[a+b+e,-e],[-e,c+d+e]],[b*R,d*R],(b+d)*R**2
def vv(A,v):return [sum(a*b for a,b in zip(r,v))for r in A]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mm(A,B):return [[dot(r,s)for s in zip(*B)]for r in A]
def calc(p,q,R,ZA,ZB):
 A,L,C=pars(p,R);B,K,D=pars(q,R)
 M=[[a+b for a,b in zip(r,s)]for r,s in zip(A,B)]
 det=M[0][0]*M[1][1]-M[0][1]*M[1][0];assert det>0 and M[0][0]>0
 for M0 in [A,B]:assert M0[0][0]>0 and M0[0][0]*M0[1][1]-M0[0][1]**2>0
 Q=[[M[1][1]/det,-M[0][1]/det],[-M[1][0]/det,M[0][0]/det]]
 v=[a+b for a,b in zip(L,K)];mu=vv(Q,v)
 S=mul(inv(sqrtI(I(det**3))),exp_interval(dot(v,mu)-C-D))
 tr=sum(mm(mm(A,B),Q)[i][i]for i in range(2));l=[a-b for a,b in zip(vv(A,mu),L)];k=[a-b for a,b in zip(vv(B,mu),K)]
 T=3*tr+2*dot(l,k);en=I(T+F(ZA*ZB,R))
 for i in range(2):
  en=add(en,scale(potential(1/Q[i][i],mu[i]**2),-ZA));en=add(en,scale(potential(1/Q[i][i],(mu[i]-R)**2),-ZB))
 pr=potential(1/(Q[0][0]+Q[1][1]-2*Q[0][1]),(mu[0]-mu[1])**2)
 en=add(en,pr);return S,mul(S,en)
def upper(H):
 p=json.loads(Path(H+'_proposal.json').read_text());R=F(str(p['R']));ZA,ZB=p['ZA'],p['ZB'];B=[tuple(F(str(x))for x in q)for q in p['basis']];c=list(map(F,p['c']))
 N=I(0);E=I(0)
 for i,(v,a)in enumerate(zip(B,c)):
  for j,(w,b)in enumerate(zip(B[:i+1],c)):
   s,h=calc(v,w,R,ZA,ZB);z=a*b*(1 if i==j else 2);N=add(N,scale(s,z));E=add(E,scale(h,z))
 assert N[0]>0
 RY=mul(E,inv(N));U=up(RY[1],10**12);print(H,'exact Rayleigh interval',float(RY[0]),float(RY[1]),'upper',U,flush=True);assert U<F('-1.15' if H=='H2'else'-2.92')
 return U
def sqrtup(x):return F(isqrt(x.numerator*10**70//x.denominator)+1,10**35)
# Independent one-center Gaussian check: a=c=1, both nuclear centers coincident, unit charges.
p=(F(1),F(0),F(1),F(0),F(0))
# calc includes nuclear repulsion, so instead use R=1 with ZB=0, no second attraction.
s,h=calc(p,p,F(1),1,0);expect=add(I(3),add(scale(potential(F(2),F(0)),-2),potential(F(1),F(0))))
ratio=mul(h,inv(s));assert max(ratio[0],expect[0])<=min(ratio[1],expect[1])
print('one-center Gaussian kinetic and Coulomb exact interval control PASS',flush=True)
prior=json.loads(Path('orientation_cert.json').read_text());reg=json.loads(Path('registry_rows.json').read_text());out=[]
for H,source,sha,oldU in [('H2','chain_2_O_R1.4_none.json','e9c58cb7f331dda7cbec8119559f5a449a1b4a91',F('-1.006235891748')),('HeH','HHe-R1.4632_q1_s0_none.json','d2593f7b84f0c871428bff46ee9bc7200e605201',F('-2.814700371020'))]:
 raw=Path(source).read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha
 o=json.loads(raw);ident=o['instance_id'];r=next(r for r in reg if r['id']==ident);q=next(q for q in prior if q['R']==r['R'])
 R=F(q['R']);h0=F(q['h0']);gap=F(q['G']);P=F(q['mean'][0]);C=F(q['variance_upper']);D=F(q['distance_upper']);base=2*h0+F(q['Za']*q['Zb'],R)
 assert sum(F(w)for _c,typ,_x,_y,w in q['features']if typ=='one')==F(q['T0'])
 wmax=F(q['T0'])
 for cen,typ,x,y,w in q['features']:
  if typ=='r':wmax+=F(w)*2*exp_interval(F(-2))[1]/(2*F(x)/R)**2
 wmax=up(wmax,10**12)
 assert wmax>0
 def floor_theta(theta):
  if theta==0:return base
  t=(gap+theta*P-sqrtup((gap-theta*P)**2+4*theta*theta*C))/2-gap*D
  L=base+max(F(0),t)
  if theta==1:assert L>=F(r['lower_total']) # original proof is substituted H with W, not actual unused positive residual
  return dn(L,10**12)
 U=upper(H);assert U<oldU and U>F(r['lower_total']);print('pair W upper',float(wmax),flush=True)
 rows=[]
 for radius in map(F,['1/10','1/5','1/4','3/10','1/2','3/4','1']):
  cand=[]
  for theta in (F(j,32)for j in range(33)):
   denom=1/radius-theta*wmax
   if denom>0:
    L=floor_theta(theta);assert L<=U
    cand.append((min(F(1),up((U-L)/denom,10**12)),theta,L))
  cap,theta,L=min(cand);bare=min(F(1),up(radius*(U-base),10**12));oldbare=min(F(1),up(radius*(oldU-base),10**12))
  assert cap<=bare<=oldbare
  rows.append({'radius':str(radius),'upper':str(cap),'theta':str(theta),'Htheta_lower':str(L),'same_trial_bare_upper':str(bare),'old_product_bare_upper':str(oldbare)})
  print(H,radius,float(cap),'theta',theta,'same-trial bare',float(bare),'old bare',float(oldbare),flush=True)
 out.append({'id':ident,'U':str(U),'Wmax':str(wmax),'rows':rows})
Path('rows.json').write_text(json.dumps(out,indent=2)+'\n')
