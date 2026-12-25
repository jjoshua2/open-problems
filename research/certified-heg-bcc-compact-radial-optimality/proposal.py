from fractions import Fraction as F
from itertools import product,combinations
from math import factorial,isqrt
from pathlib import Path
import json,hashlib
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=at(F(1,5),24);c,d=at(F(1,239),12);pl,ph=16*a-4*d,16*b-4*c
def cb(x,S=10**9):
 l,h=0,1
 while F(h,S)**3<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,S)**3<=x:l=m
  else:h=m
 return F(l,S),F(h,S)
def upp(x,S=10**12):return F(-((-x.numerator*S)//x.denominator),S)
def low(x,S=10**12):return F(x.numerator*S//x.denominator,S)
# For finite shells rational exp upper (coarse rational evaluation to reduce huge arithmetic)
assert sum((pl/4)**i/factorial(i)for i in range(10))>2
def ee(z):
 x=low(pl*z,10**8)
 return upp(1/sum(x**i/factorial(i)for i in range(32)),10**30)
# real cutoff k in [-8,8]^3, k=2R all same parity; reciprocal n integer even sum [-4,4]
from collections import Counter
real=Counter(sum(i*i for i in k)for k in product(range(-8,9),repeat=3) if any(k) and k[0]%2==k[1]%2==k[2]%2)
rec=Counter(sum(i*i for i in k)for k in product(range(-4,5),repeat=3) if any(k) and sum(k)%2==0)
def rt(s):
 z=F(s,4)
 base=ee(z)/(2*pl*z)*(1-F(1,2)/ph/z+F(3,4)/pl**2/z**2)
 if s<=16:
  # alternating Taylor partial ending negative, all subsequent term magnitude decreasing
  n=81;assert ph*z<n
  ser=sum((-1)**k*(ph if k%2 else pl)**k*z**k/(factorial(k)*(2*k+1))for k in range(n+1-1))
  assert (n-1)%2==0 # use one extra negative term
  ser-= (ph*z)**n/(factorial(n)*(2*n+1))
  S=10**15;l=isqrt(z.numerator*S*S//z.denominator)
  return min(base,F(S,l)/2-ser)
 return base
def gt(s):return ee(F(s))/(pl*s)
# tail using k max>=9, exp(-πk²/4)<2^-k², remaining scalar rational prefactors <2
q=F(1,2)
tail=2*6*q**81/(1-q**19)*(1+2*q/(1-q**3))**2
M=-2+sum(n*rt(s)for s,n in real.items())+sum(n*gt(s)for s,n in rec.items())+2*tail
assert M<0
alo,ahi=cb(8*pl/3)[0],cb(8*ph/3)[1]
mad=upp(M/ahi);assert mad<-F(89,100)
print('BCC Madelung upper',mad,float(mad),'a bounds',alo,ahi)
# Independent primitive reciprocal lattice and finite tiling exact distances (integer doubled coordinates).
for m in (1,2,3,4):
 P={tuple(2*i+s for i in x)for x in product(range(m),repeat=3)for s in (0,1)}
 assert len(P)==2*m**3
 R={(i,j,k)for i,j,k in product(range(2*m),repeat=3)if i%2==j%2==k%2}
 assert P==R
 assert all((sum(min(abs(a-b),2*m-abs(a-b))**2 for a,b in zip(x,y))>=3)for x,y in combinations(P,2))
# Universal nval lower per scaled electron: finite reference kinetic from exact shell counts;
# upper energy prior HF: Kfill exact (cancel) − c/r. Using audited predecessor c≥.9−slack/r.
def kfill_hi(N):
 Llo=cb(4*pl*N/3)[0]
 modes=sorted(sum(i*i for i in x)for x in product(range(-8,9),repeat=3))
 assert modes[N//2]<81 and modes[N//2]>modes[N//2-1]
 return upp(4*ph**2*sum(modes[:N//2])/(N*Llo**2))
def kfill(N):
 Lhi=cb(4*ph*N/3)[1]
 modes=sorted(sum(i*i for i in x)for x in product(range(-8,9),repeat=3))
 assert modes[N//2]<81 and modes[N//2]>modes[N//2-1]
 return low(4*pl**2*sum(modes[:N//2])/(N*Lhi**2))
def bcc_upper(r,N=None):
 # b/r grid exact, b<=sqrt3*a_conv/4 (strict disjoint balls).
 fit=[]
 for p in range(1,11):
  # exact beta integral via polynomial expansion independently verifies K and <x²>.
  from math import comb
  norm=sum(F((-1)**j*comb(2*p,j),2*j+3)for j in range(2*p+1))
  kin=2*p*p*sum(F((-1)**j*comb(2*p-2,j),2*j+5)for j in range(2*p-1))/norm
  mom=sum(F((-1)**j*comb(2*p,j),2*j+5)for j in range(2*p+1))/norm
  assert kin==F(3*p*(4*p+3),4*(2*p-1)) and mom==F(3,4*p+5)
  for i in range(20,100):
   z=F(i,100)
   if 16*z*z>=3*alo*alo:continue
   U=mad+kin/(r*z*z)+(1-(F(1,N)if N else 0))*z*z*mom/2
   fit.append((U,z,p))
 return min(fit)
def D(a,b,w):
 y=b/a
 assert 0<y<2
 pbb=F(6,5)-y*y/2+3*y**3/16-y**5/160
 pss=1-y/4
 t=abs(1-y)
 pbs=(F(3,4)*(1-t*t)-F(1,8)*(1-t**4)+y)/(2*y)
 v=(1/y-w*w*pbb-2*w*(1-w)*pbs-(1-w)**2*pss)/a
 assert v>0
 return v
def cost(a,w):return (F(1,2)+w*w/10)/a+(F(1,2)-w/5)*a*a
bs=[F(i,100)for i in (10,25,40,50,60,75,100)]
# Select fixed small grid, optimize exact rationals, no FP comparisons.
grid=[]
for b in bs:
 a=[]
 for j in range(60,201):
  for w in [F(0),F(1,4),F(1,2),F(3,4),F(1)]:
   r=F(j,100)
   if b>=2*r:continue
   a.append((r,w,cost(r,w),D(r,b,w)))
 grid.append((b,a))
def caps(c):
 res=[]
 for b,G in grid:
  # N^-1 unordered pair count factor 2 in mean ordered number of neighbors.
  base=2*(F(9,10)-c)/D(F(1),b,F(1))
  v,a,w=min((2*(k-c)/d,a,w)for a,w,k,d in G)
  assert v<=base and v>=0
  res.append(dict(b=str(b),baseline=str(upp(base)),cap=str(upp(v)),a=str(a),w=str(w),close_fraction=str(min(1,upp(v)))))
 return res

# Gen exact polynomial matrices for (1-x²) x^(2i)
from functools import lru_cache
@lru_cache(None)
def mat(n):
 S=[[F(1,2*(i+j)+3)-F(2,2*(i+j)+5)+F(1,2*(i+j)+7)for j in range(n)]for i in range(n)]
 R=[[F(1,2*(i+j)+5)-F(2,2*(i+j)+7)+F(1,2*(i+j)+9)for j in range(n)]for i in range(n)]
 K=[[sum(F(a*b*ca*cb,2*(a+b+1))for a,ca in [(2*i,1),(2*i+2,-1)]for b,cb in [(2*j,1),(2*j+2,-1)] if a*b) for j in range(n)]for i in range(n)]
 # derivative integral x^(a+b), coefficient half
 return S,K,R
def dot(v,M,w):return sum(v[i]*M[i][j]*w[j]for i in range(len(v))for j in range(len(w)))
@lru_cache(None)
def basis(n):
 S,K,R=mat(n)
 vs=[]
 for i in range(n):
  v=[F(int(k==i))for k in range(n)]
  for w in vs:
   t=dot(v,S,w)/dot(w,S,w);v=[a-t*b for a,b in zip(v,w)]
  assert all(dot(v,S,w)==0 for w in vs)
  assert dot(v,S,v)>0
  vs.append(v)
 return vs
def trial(N,r,z,n):
 import numpy as np
 from scipy.linalg import eigh
 S,K,R=mat(n);vs=basis(n)
 fac=np.sqrt(np.array([float(dot(v,S,v))for v in vs]))
 k=np.array([[float(dot(v,K,w))for w in vs]for v in vs])/fac[:,None]/fac[None,:]
 Rr=np.array([[float(dot(v,R,w))for w in vs]for v in vs])/fac[:,None]/fac[None,:]
 h=k/(float(r*z*z))+float((1-F(1,N)if N else 1)*z*z/2)*Rr
 e,v=eigh(h,subset_by_index=[0,0]);t=v[:,0]/fac
 raw=t@np.array([[float(x)for x in w]for w in vs]);q=[int(round(x/max(abs(raw))*10**14))for x in raw];assert any(q)
 den=dot(q,S,q);assert den>0
 kin=dot(q,K,q)/den;mom=dot(q,R,q)/den
 U=mad+kin/(r*z*z)+(1-(F(1,N)if N else 0))*z*z*mom/2
 return U,q,kin,mom
# Verify basis embedding against prior (1-x²)^p via exact binomial expansions.
from math import comb
for p in range(1,11):
 q=[(-1)**i*comb(p-1,i)for i in range(p)];S,K,R=mat(p)
 assert dot(q,K,q)/dot(q,S,q)==F(3*p*(4*p+3),4*(2*p-1))
 assert dot(q,R,q)/dot(q,S,q)==F(3,4*p+5)
# Tested same support z chosen by old optimized single-polynomial vs slightly larger legal radius.
out=[]
for N,rr in [(54,[10,15,20,50,100]),(27,[10,30,50,70,90]),(64,[80,90,100,125]),(216,[80,90,100,125]),(512,[80,90,100,125]),(None,[10,15,20,30,40,50,75,100,150,200])]:
 for r0 in rr:
  r=F(r0);old,z0,p=bcc_upper(r,N);rows=[]
  for z in {z0,F(87944126,10**8)}:
   assert 16*z*z<3*alo*alo
   for n in (4,8,12):
    U,q,kin,mom=trial(N,r,z,n)
    rows.append(dict(z=str(z),n=n,q=q,U=str(upp(U)),kin=str(kin),mom=str(mom),gain=str(low(old-U))))
  w=min(rows,key=lambda x:F(x['U']))
  print(N,r0,'old',float(old/r),'new',float(F(w['U'])/r),'gain',float((old-F(w['U']))/r),'n',w['n'],'radius',w['z'])
  out.append(dict(N=N,rs=r0,old=str(upp(old)),oldz=str(z0),oldp=p,selected=w,rows=rows))
print('WITNESS',json.dumps(out,separators=(',',':')))
