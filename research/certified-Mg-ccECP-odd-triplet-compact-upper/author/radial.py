"""Directed fixed precision elementary integrals in x=4000 r; no floating proof."""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
import math,hashlib,time,os,resource,json
from pathlib import Path
S=10**60
E=10**40
U=4000
DEADLINE=float(os.environ['HARD_DEADLINE'])
START=float(os.environ['HARD_START'])
def req(c,m):
 if not c:raise ValueError(m)
def scratch():
 return sum(f.stat().st_size for d in Path('.').iterdir() if d.name!='INDEX' for f in ([d] if d.is_file() else d.rglob('*')) if f.is_file())
def guard():
 req(time.time()<DEADLINE-5,'wall cap');req(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<512*1024,'RSS cap');req(scratch()<128*2**20,'scratch cap')
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def iv(x):x=F(x);return floor(x*S),ceil(x*S)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def scale(a,c):
 c=F(c);x,y=F(a[0])*c,F(a[1])*c;return floor(min(x,y)),ceil(max(x,y))
def mul(a,b):
 z=[x*y for x in a for y in b];return min(z)//S,-(-max(z)//S)
def of(a):return tuple(F(x,S) for x in a)
def clean(p):return {i:v for i,v in p.items() if v}
def plus(a,b):
 z=defaultdict(F,a)
 for k,v in b.items():z[k]+=v
 return clean(z)
def times(a,b):
 z=defaultdict(F)
 for i,v in a.items():
  for j,w in b.items():z[i+j]+=v*w
 return clean(z)
def shift(p,k):return {i+k:v for i,v in p.items()}
@lru_cache(None)
def logratio(a,b):
 a,b=F(a),F(b);req(0<a<=b,'log domain')
 z=(b-a)/(b+a);req(z<=F(1,3),'log ratio cap')
 zi=iv(z);z2=mul(zi,zi);p=zi;tot=(0,0)
 for j in range(96):
  tot=add(tot,scale(p,F(2,2*j+1)));p=mul(p,z2)
 tail=scale(p,F(2,193)/(1-z*z));return tot[0],tot[1]+max(0,tail[1])
@lru_cache(None)
def powerdiff(a,b,k):
 req(k!=0 and (a!=0 or k>0),'power endpoint')
 return (F(b)**k-F(a)**k)/k
def integrate(p,a,b):
 a,b=F(a),F(b);req(0<=a<=b,'integral domain')
 rational=F(0);log=F(0)
 for k,c in p.items():
  if k==-1:log+=c
  else:rational+=c*powerdiff(a,b,k+1)
 ans=iv(rational)
 if log:
  req(a>0,'origin logarithm')
  ans=add(ans,scale(logratio(a,b),log))
 return ans
def integrate_exact(p,a,b):
 req(-1 not in p,'exact rational requested log');return sum((v*powerdiff(F(a),F(b),i+1) for i,v in p.items()),F(0))
def affine(y0,y1,a,b):
 return clean({0:F(y0)-F(y1-y0,b-a)*a,1:F(y1-y0,b-a)})
def polys(q,r,nodes):return [times(affine(q[i],q[i+1],a,b),affine(r[i],r[i+1],a,b)) for i,(a,b) in enumerate(zip(nodes,nodes[1:]))]
def inneranti(p,k):return {i+k+1:v/F(i+k+1) for i,v in p.items()}
def evaluate_poly(p,x):return sum((v*x**i for i,v in p.items()),F(0))
def radial_pair(P,Q,k,nodes,den=1,receipt=False):
 # Prefix inner primitive; both orientations separately, actual exact signed cells.
 pp=F(0);qq=F(0);z=(0,0);chunks=[];ch=(0,0);hs=hashlib.sha256()
 req(type(k)is int and 0<=k<=4,'multipole')
 for i,(a,b) in enumerate(zip(nodes,nodes[1:])):
  if i%100==0:guard()
  A=inneranti(P[i],k);B=inneranti(Q[i],k)
  A=plus(A,{0:pp-evaluate_poly(A,a)});B=plus(B,{0:qq-evaluate_poly(B,a)})
  # outer s^-k-1 * opposite product, sum orientation polynomials, no omitted diagonal
  cell=integrate(shift(plus(times(Q[i],A),times(P[i],B)),-k-1),a,b)
  pp=evaluate_poly(A,b);qq=evaluate_poly(B,b)
  z=add(z,cell);ch=add(ch,cell)
  if receipt:
   hs.update(f'{i},{cell[0]},{cell[1]}\n'.encode())
   if (i+1)%100==0 or i+1==len(nodes)-1:
    chunks.append([i+1,ch[0],ch[1],hs.hexdigest()]);ch=(0,0);hs=hashlib.sha256()
 return scale(z,F(1,U*den)),chunks
# 40-digit directed node exp enclosures; physical exact source parameters passed explicitly.
def ei(v):v=F(v);return floor(v*E),ceil(v*E)
def ea(a,b):return a[0]+b[0],a[1]+b[1]
def em(a,b):
 z=[x*y for x in a for y in b];return min(z)//E,-(-max(z)//E)
def es(a,c):
 c=F(c);x=F(a[0])*c;y=F(a[1])*c;return floor(min(x,y)),ceil(max(x,y))
@lru_cache(None)
def expneg(x):
 x=F(x);req(x>=0,'exp domain')
 if x>=120:return (0,1)
 j=0;y=x
 while y>F(1,8):y/=2;j+=1
 yi=ei(y);p=ei(1);z=p
 for k in range(1,41):p=es(em(p,yi),F(1,k));z=ea(z,p)
 tail=es(em(p,yi),F(1,41)/(1-y/F(42)))
 lo=E*E//(z[1]+tail[1]);hi=-(-E*E//z[0]);out=(lo,hi)
 for _ in range(j):out=em(out,out)
 return out
def xup(x):return F(x[1],E)
def potential(nodes,pars):
 A,B,C,c,d,channels=pars
 def node(i):
  r=F(i,U);sq=r*r
  ea0,eb,ec=(expneg(t*sq) for t in (A,B,C))
  f=es(ea(ea0,ei(-1)),F(2,r)) if r else ei(0)
  local=ea(ea(f,es(eb,c*r)),es(ec,d))
  ex=[[expneg(alpha*sq) for alpha,coeff in ch] for ch in channels]
  values=[]
  for ch,exi in zip(channels,ex):
   v=local
   for (alpha,coef),exj in zip(ch,exi):v=ea(v,es(exj,coef))
   values.append(v)
  return (r,ea0,eb,ec,local,ex,values)
 out=[];prev=node(nodes[0])
 for i,j in enumerate(nodes[1:]):
  if i%100==0:guard()
  nxt=node(j);x,y=prev[0],nxt[0];h=y-x
  cur1=3*A*A*y+F(4,3)*A**3*y**3
  if x:
   cur2=(4*A*A*y+2*A/x)*xup(prev[1])+2*(1-F(nxt[1][0],E))/x**3
   cur1=min(cur1,cur2)
  cur=2*cur1+abs(c)*(4*B*B*y**3+6*B*y)*xup(prev[2])+abs(d)*(4*C*C*y*y+2*C)*xup(prev[3])
  ccur=[]
  for ch,exi in zip(channels,prev[5]):
   ccur.append(cur+sum(abs(coef)*(4*a*a*y*y+2*a)*xup(e) for (a,coef),e in zip(ch,exi)))
  cells=[]
  for l,(p,q,curv) in enumerate(zip(prev[6]+[prev[4]],nxt[6]+[nxt[4]],ccur+[cur])):
   err=ceil(curv*h*h*E/8)
   cells.append(((F(p[0]-err,E),F(q[0]-err,E)),(F(p[1]+err,E),F(q[1]+err,E))))
  out.append(cells);prev=nxt
 return out
def sign_split(y0,y1,z0,z1,a,b):
 cuts={F(a),F(b)}
 for l,r in ((y0,y1),(z0,z1)):
  if l*r<0:cuts.add(F(a)-F(l*(b-a),r-l))
 return sorted(cuts)
def onebody(q,r,l,nodes,P,env,den,receipt=False):
 # exact mixed radial norm and kinetic, rigorously signed potential & centrifugal.
 norm=F(0);kin=F(0);pot=(0,0);cent=(0,0);chunks=[];ch=(0,0);hs=hashlib.sha256()
 for i,(a,b) in enumerate(zip(nodes,nodes[1:])):
  if i%100==0:guard()
  pp=P[i];norm+=integrate_exact(pp,a,b);kin+=F((q[i+1]-q[i])*(r[i+1]-r[i]),b-a)*U/2
  cen=scale(integrate(shift(pp,-2),a,b),F(U*l*(l+1),2)) if l else (0,0)
  lo,hi=env[i][l];lp=affine(*lo,a,b);hp=affine(*hi,a,b)
  # generic exact split at both radial roots
  cuts=sign_split(q[i],q[i+1],r[i],r[i+1],a,b);pv=(0,0)
  for aa,bb in zip(cuts[:-1],cuts[1:]):
   positive=evaluate_poly(pp,(aa+bb)/2)>=0
   x=integrate_exact(times(pp,lp if positive else hp),aa,bb);y=integrate_exact(times(pp,hp if positive else lp),aa,bb)
   req(x<=y,'signed potential interval');pv=add(pv,(floor(x*S/U),ceil(y*S/U)))
  pot=add(pot,pv);cent=add(cent,cen);cell=add(pv,cen);ch=add(ch,cell)
  if receipt:
   hs.update(f'{i},{cell[0]},{cell[1]}\n'.encode())
   if (i+1)%100==0 or i+1==len(nodes)-1:chunks.append([i+1,*ch,hs.hexdigest()]);ch=(0,0);hs=hashlib.sha256()
 h=scale(add(add(pot,cent),iv(kin)),F(1,den));return norm/F(U*den),h,chunks
