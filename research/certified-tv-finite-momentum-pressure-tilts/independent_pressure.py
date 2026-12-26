"""Independent exact pressure evaluator of every selected tilt and entropy bound.
Uses literal histogram convolution, exact algebraic half-angle cosine, different
canonical pair-distance DP and directed decimal-grid interval arithmetic."""
from fractions import Fraction as F
from math import isqrt,comb
from pathlib import Path
from functools import lru_cache
import json
S=10**36
def fl(a,b):return a//b
def ce(a,b):return -((-a)//b)
class I:
 def __init__(self,x=0,y=None):
  if isinstance(x,I):self.l,self.h=x.l,x.h
  else:
   a=F(x)*S;b=F(x if y is None else y)*S
   self.l=fl(a.numerator,a.denominator);self.h=ce(b.numerator,b.denominator)
 @classmethod
 def raw(cls,l,h):s=object.__new__(cls);s.l,s.h=l,h;assert l<=h;return s
 def __add__(self,x):x=I(x);return I.raw(self.l+x.l,self.h+x.h)
 __radd__=__add__
 def __neg__(self):return I.raw(-self.h,-self.l)
 def __sub__(self,x):return self+-I(x)
 def __rsub__(self,x):return I(x)+-self
 def __mul__(self,x):
  x=I(x);p=[a*b for a in (self.l,self.h)for b in(x.l,x.h)];return I.raw(fl(min(p),S),ce(max(p),S))
 __rmul__=__mul__
 def __truediv__(self,x):
  x=I(x);assert x.l>0;p=[F(a*S,b)for a in(self.l,self.h)for b in(x.l,x.h)]
  return I.raw(min(y.numerator//y.denominator for y in p),max(ce(y.numerator,y.denominator)for y in p))
 def __rtruediv__(self,x):return I(x)/self
 def sqrt(self):
  assert self.l>=0;a=isqrt(self.l*S);b=isqrt(self.h*S);return I.raw(a,b+(b*b<self.h*S))
 @property
 def low(self):return F(self.l,S)
 @property
 def high(self):return F(self.h,S)
def exp_pos(x):
 assert x.l>=0;n=0
 while x.h>S//2:x=x/2;n+=1
 t=I(1);z=t
 for j in range(1,41):t=t*x/j;z+=t
 tail=t*x/41/(1-x/42);z=I.raw(z.l,z.h+tail.h)
 for _ in range(n):z=z*z
 return z
def exp(x):
 x=I(x)
 if x.l>=0:return exp_pos(x)
 if x.h<=0:return 1/exp_pos(-x)
 return I.raw((1/exp_pos(I.raw(-x.l,-x.l))).l,exp_pos(I.raw(x.h,x.h)).h)
def lognorm(x):
 u=(x-1)/(x+1);u2=u*u;term=u;z=term
 for j in range(1,46):term=term*u2;z+=term/(2*j+1)
 tail=2*term*u2/93/(1-u2)
 z=2*z;rem=max(abs(tail.l),abs(tail.h));return I.raw(z.l-rem,z.h+rem)
LN2=lognorm(I(2))
def lp(p):
 assert p>0
 k=p.bit_length()-S.bit_length();q=F(p,S)/(2**k) if k>=0 else F(p,S)*(2**(-k))
 while q<1:q*=2;k-=1
 while q>=2:q/=2;k+=1
 x=I(q);assert x.l>=S-2 and x.h<=2*S+2
 return lognorm(x)+k*LN2
def log(x):
 x=I(x);assert x.l>0;return I.raw(lp(x.l).l,lp(x.h).h)
# Algebraic cos π/16 via three half-angle roots and exact Chebyshev recurrence; no trig Taylor.
c=((1+((1+I(F(1,2)).sqrt())/2).sqrt())/2).sqrt()
COS=[I(1),c]
for j in range(2,17):COS.append(2*c*COS[-1]-COS[-2])
def cs(k):
 k=k%32;return COS[min(k,32-k)]
assert cs(0).l==S and cs(8).l<=0<=cs(8).h and cs(16).l<=-S<=cs(16).h
# Input independent integer histograms computed by independent_hist.py.
def load(n):return json.load(open(n+'.json'))
HIST={('Q',2):load('Q4'),('stripe',2):load('S4'),('Q',1):load('R32')}
Zatom=load('Z_atom');Aseam=load('A_seam')
prior={(x['d'],x['V'],F(x['T'])):(F(x['new']),F(x['upper']))for x in json.load(open('prior_pressure.json'))}
@lru_cache(None)
def free(d,T):
 L=32 if d==1 else 8;N=L if d==1 else L*L;k=N//2
 # DP for positive pair-distance moment B(S)=Σ_{i<j}|u_i-u_j|²
 # B(S∪j)=B(S)+2|S|−2 Re(u_j*Σ_old u).
 z=[I(1)]+[I(0)]*k;x=[I(0)]*(k+1);y=x[:];dist=x[:];a=b=I(0)
 for i,j in ((i,j)for i in range(L)for j in range(1 if d==1 else L)):
  rx=cs(i*(32//L));ry=cs(8-i*(32//L));other=I(0)if d==1 else cs(j*4)
  v=exp(2*(rx+other)/T);a+=v;b+=v*rx
  for n in range(k,0,-1):
   zz,xx,yy,dd=z[n-1],x[n-1],y[n-1],dist[n-1]
   dist[n]+=v*(dd+2*(n-1)*zz-2*(rx*xx+ry*yy))
   x[n]+=v*(xx+rx*zz);y[n]+=v*(yy+ry*zz);z[n]+=v*zz
 cfree=d*dist[k]/(z[k]*N*N)
 r=b/a;assert 0<r.l<=r.h<S
 u=(-log(1-r*r)/(2*d)).low
 return log(z[k]),cfree,k*log(a/N),u
@lru_cache(None)
def hist(d,x,mode):
 N=32 if d==1 else 64;k=N//2;a=F(x)*(F(4,3)if d==2 else 1)
 R=[I(0)]*(k+1);E={e:exp(-a*e)for e in {h[1]for h in HIST[mode,d]}}
 for r,e,n in HIST[mode,d]:R[r]+=n*E[e]
 return R
@lru_cache(None)
def atom(d,x):
 if d==1:return log(sum(hist(d,x,'Q'))).low
 E={e:exp(-x*e)for e,n in Zatom}
 Z=sum(n*E[e]for e,n in Zatom);C=sum(n*E[e]for e,n in Aseam)
 return (log(Z)-x*C/Z).low
@lru_cache(None)
def base(d,V,T):
 N=32 if d==1 else 64;k=N//2;dim=log(comb(N,k))
 Z,C,H,u=free(d,T)
 low=max((dim-F(V*d*k*(k-1),N-1)/T).low,(Z-N*V*C/T).low,atom(d,F(V)/T))
 if (d,V,T)in prior:low=max(low,-N*prior[d,V,T][1]/T)
 return low,H,u,dim
@lru_cache(None)
def tilt(d,V,T,mode,l,obs,pair):
 N=32 if d==1 else 64;low,H,u,dim=base(d,V,T)
 A=hist(d,F(V)/T+(u if pair else 0),mode)
 W=[]
 for r in range(N//2+1):
  m=F(4*r,N)-1;f=m*m if obs=='M2'else F(abs(m)>F(1,2))
  W.append(exp(l*N*f))
 Z=H+log(sum(a*b for a,b in zip(A,W)))
 if l==0:return Z.high
 return (Z-low)/(l*N) if l>0 else -(Z-low)/(-l*N)
@lru_cache(None)
def deficit(d,V,T,alpha):
 N=32 if d==1 else 64;low,H,u,dim=base(d,V,T)
 t=T/alpha;up=tilt(d,V,t,'Q',F(0),'M2',True)
 if (d,V,t)in prior:up=min(up,-N*prior[d,V,t][0]/t)
 return ((I(up)-alpha*low+(alpha-1)*dim)/(alpha-1)).high
def ent(d,V,T,l,obs,alpha):
 N=32 if d==1 else 64;k=N//2
 low,H,u,dim=base(d,V,T);D=deficit(d,V,T,alpha)
 A=[]
 for r in range(k+1):
  m=F(4*r,N)-1;f=m*m if obs=='M2'else F(abs(m)>F(1,2))
  A.append(comb(k,r)**2*exp(l*N*f))
 z=I(D)+log(sum(A))-dim
 return z/(l*N) if l>0 else -z/(-l*N)
out=json.load(open('rows.json'))['high'];count=0
for row in out:
 d,V,T=row['d'],row['V'],F(row['T']);mode=row['mode'];N=32 if d==1 else 64
 low,H,u,dim=base(d,V,T)
 assert F(row['base_L'])<=low/N and F(row['GT_pair_u'])<=u
 alpha=F(row['entropy_alpha']);D=deficit(d,V,T,alpha);assert D/N<=F(row['entropy_deficit_per_site'])
 for obs,key in [('M2','M2'),('event','event')]:
  x=row[key]
  a=tilt(d,V,T,mode,F(x['direct_lambda']),obs,True);b=tilt(d,V,T,mode,F(x['plain_lambda']),obs,False)
  e=ent(d,V,T,F(x['entropy_lambda']),obs,alpha)
  an=tilt(d,V,T,mode,-F(x['negative_lambda']),obs,True);en=ent(d,V,T,-F(x['negative_entropy_lambda']),obs,alpha)
  assert a.high<=F(x['direct']) and b.high<=F(x['plain']) and e.high<=F(x['entropy']),(row,obs,'upper')
  assert an.low>=F(x['negative_direct']) and en.low>=F(x['negative_entropy']),(row,obs,'lower')
  upper=min(F(1),a.high,b.high,e.high)
  lower=max(F(0),an.low,en.low)
  if key=='event':upper=min(upper,F(row['M2']['hi'])/(F(1,2)+F(4,N))**2)
  assert upper<=F(x['hi']) and lower>=F(x['lo'])
  count+=1
print('independent selected pressure/entropy/direct/plain/negative/Markov all',count,'observable rows PASS')
