from fractions import Fraction as F
from math import isqrt,ceil,floor
from pathlib import Path
from functools import lru_cache
import json,sys,hashlib
P=Path(sys.argv[1]);S=10**17
def iv(x):
 x=F(x)*S;return floor(x),ceil(x)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
 v=[x*y for x in a for y in b];return min(v)//S,-(-max(v)//S)
def div(a,b):
 assert b[0]>0;v=[F(x*S,y)for x in a for y in b];return floor(min(v)),ceil(max(v))
def at(q,N):
 x=sum(F((-1)**i,(2*i+1)*q**(2*i+1))for i in range(N));y=x+F((-1)**N,(2*N+1)*q**(2*N+1));return floor(min(x,y)*S),ceil(max(x,y)*S)
PI=add(mul(iv(16),at(5,40)),neg(mul(iv(4),at(239,20))))
@lru_cache(None)
def trig(r,sin=False):
 x=mul(PI,iv(r));term=x if sin else iv(1);out=term;xx=mul(x,x)
 for k in range(1,30):
  term=neg(div(mul(term,xx),iv((2*k)*(2*k+1)if sin else (2*k)*(2*k-1))));out=add(out,term)
 tail=neg(div(mul(term,xx),iv(60*61 if sin else 59*60)));err=max(abs(v)for v in tail);return out[0]-err,out[1]+err
def mx(a):return max(abs(x)for x in a)
def sqrtup(z):
 x=isqrt(z);return x+int(x*x<z)
# independently derive 1D average from sine endpoint differences instead of midpoint sinc.
M=512;C=[trig(F(i,M))for i in range(M+1)];W=[(0,0)]*(M+1)
for i in range(M):
 mean=div(add(trig(F(i+1,M),True),neg(trig(F(i,M),True))),mul(PI,iv(F(1,M))))
 alpha=div(add(mean,neg(C[i+1])),add(C[i],neg(C[i+1])));alpha=(max(0,alpha[0]),min(S,alpha[1]))
 W[i]=add(W[i],alpha);W[i+1]=add(W[i+1],add(iv(1),neg(alpha)))
W=[div(w,iv(M))[1]for w in W]
@lru_cache(None)
def int0(a,b,ch):
 assert b>=0;A=iv(a);B=[mul(iv(2*b),c)for c in C];out=0
 for i,u in enumerate(C):
  wi=W[i];bi=B[i]
  for j,v in enumerate(C[:i+1]):
   g=mx(add(u,v if ch=='s' else neg(v)));c=mx(add(A,neg(add(bi,B[j]))))
   out+=(1 if i==j else 2)*wi*W[j]*sqrtup(g*g+c*c)
 return F(out,S**3)
D={r['id']:r for r in json.load(open(P/'derived.json'))}
rows=json.load(open(P/'pair_structure_bounds.json'));base={}
new={r['id']:r for r in json.load(open(P.parent/'qmbl_Hubbard_U6_stronger_affine_transfer_correction/registry_rows.json'))}
def ku(id):
 x=D[id];U=F(x['U']);k=F(x['upper'])-U*F(x['D_lower'])
 if id not in new:return k,k
 y=new[id];kk=F(y['upper'])-U*max(F(x['D_lower']),F(y['strict_doublon_lower']));assert kk<k;return k,kk
updates=[]
for row in rows:
 id,ch=row['id'],row['channel'];n=F(D[id]['density']);k,kk=ku(id);a,b,aa=map(F,[row['a'],row['b'],row['density_a']])
 assert k==F(row['kinetic_upper']);v=int0(a,b,ch);v0=int0(aa,F(0),ch);amp=(a*(n-1)+b*k+v)/2;baseamp=(aa*(n-1)+v0)/2
 assert amp>=0 and baseamp>=0 and amp**2<=F(row['bound']) and baseamp**2<=F(row['naive_density_upper']) and F(row['bound'])<F(row['naive_density_upper']),(id,ch,float(amp**2),row['bound'])
 # comparator is a specific valid density-only upper, both endpoints independently reproduce.
 base[id,ch]=F(row['naive_density_upper'])
 if kk<k:
  amp=(a*(n-1)+b*kk+v)/2;assert amp>=0
  B=F(ceil(amp**2*10**10),10**10);assert B<=F(row['bound']);updates.append(dict(id=id,channel=ch,old=row['bound'],new=str(B),k=str(kk),integral=str(v)))
print('Q0 independent directed audit PASS',len(rows),flush=True)
M=256;CC=[trig(F(i,M))for i in range(M+1)];SS=[trig(F(i,M),True)for i in range(M+1)];mass=[1]+[2]*(M-1)+[1]
# Exact upper of supremum radial quadratic, using Euclidean R upper and D upper.
def vup(R,D):
 if R>=4*D:return (R+1)//2
 return D+(R*R+16*D-1)//(16*D)
@lru_cache(None)
def intq(a,b,qx,qy):
 assert b>=0
 A=iv(a);c1=trig(qx/2);c2=trig(qy/2);s1=trig(qx/2,True);s2=trig(qy/2,True)
 X=[mul(mul(iv(2*b),c1),x)for x in CC];Y=[mul(mul(iv(2*b),c2),x)for x in CC]
 V=[mul(mul(iv(b),s1),x)for x in SS];Z=[mul(mul(iv(b),s2),x)for x in SS];I=0
 for i,u in enumerate(CC):
  wi=mass[i];x=X[i];v=V[i]
  for j,w in enumerate(CC):
   g=mx(add(u,neg(w)));c=mx(add(A,neg(add(x,Y[j]))));R=sqrtup(g*g+c*c)
   d1=mx(add(v,Z[j]));d2=mx(add(v,neg(Z[j])));I+=wi*mass[j]*(vup(R,d1)+vup(R,d2))
 return F(I,8*M*M*S)+(F(PI[1],S*M))**2*(1+4*b)/8
rows=json.load(open(P/'finiteQ_pair_bounds.json'))
for row in rows:
 id=row['id'];n=F(D[id]['density']);k,kk=ku(id);a,b,qx,qy=map(F,[row['a'],row['b'],row['Qx_pi'],row['Qy_pi']])
 assert k==F(row['kinetic_upper']);v=intq(a,b,qx,qy);amp=(a*(n-1)+b*k)/2+v
 assert amp>=0 and amp**2<=F(row['bound']) and F(row['bound'])<F(row['density_only'])==base[id,'d'],(id,qx,qy,float(amp**2),row['bound'])
 if kk<k:
  amp=(a*(n-1)+b*kk)/2+v;assert amp>=0;B=F(ceil(amp**2*10**10),10**10);assert B<=F(row['bound']);updates.append(dict(id=id,channel='d',Qx_pi=str(qx),Qy_pi=str(qy),old=row['bound'],new=str(B),k=str(kk),integral=str(v)))
print('finite-Q independent directed audit PASS',len(rows),flush=True)
print('UPDATED',json.dumps(updates),flush=True)
