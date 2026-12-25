import sys,hashlib,pathlib
b=pathlib.Path(sys.argv[1]).read_bytes();assert hashlib.sha256(b).hexdigest()=="ad211ff6eb06665f9ef472239a4140c33e759578ebc8fd5c9a444c91106f4bd3"
s=b.decode();exec(compile(s[:s.index("DATA=")],"frozen_source_prefix","exec"),globals())

import itertools
@lru_cache(None)
def cgq(a,ma,b,mb,c,mc):
 if ma+mb!=mc or not abs(a-b)<=c<=a+b or (a+b+c)%2 or abs(ma)>a or abs(mb)>b or abs(mc)>c:return F(0),0
 f=lambda x:math.factorial(x//2)
 s=F(0)
 for k in range(0,a+b-c+1,2):
  d=[k,a+b-c-k,a-ma-k,b+mb-k,c-b+ma+k,c-a-mb+k]
  if min(d)>=0:s+=F((-1)**(k//2),math.prod(map(f,d)))
 p=F((c+1)*f(a+b-c)*f(a-b+c)*f(-a+b+c)*f(a+ma)*f(a-ma)*f(b+mb)*f(b-mb)*f(c+mc)*f(c-mc),f(a+b+c+2))
 return p*s*s,1 if s>0 else -1 if s<0 else 0
def exact_zero(k1,s1,s2,k2,K,a1,a2,b1,b2):
 groups=[]
 for M in ms(K):
  for mb2 in ms(b2):
   mb1=mb2+M
   for mu1 in ms(k1):
    for m2 in ms(JS[s2]):
     ma2=mb2-m2;ma1=ma2+mu1;m1=mb1-ma1
     if abs(ma2)>a2 or abs(ma1)>a1 or abs(m1)>JS[s1]:continue
     args=[(b2,mb2,K,M,b1,mb1),(k1,mu1,k2,M-mu1,K,M),(a2,ma2,k1,mu1,a1,ma1),(JS[s2],m2,k2,M-mu1,JS[s1],m1),(a1,ma1,JS[s1],m1,b1,mb1),(a2,ma2,JS[s2],m2,b2,mb2)]
     q=F(1);sg=1
     for arg in args:
      a,b=cgq(*arg)
      if not b:sg=0;break
      q*=a;sg*=b
     if not sg:continue
     for i,(g,z) in enumerate(groups):
      x=q/g;u,v=math.isqrt(x.numerator),math.isqrt(x.denominator)
      if u*u==x.numerator and v*v==x.denominator:groups[i]=(g,z+sg*F(u,v));break
     else:groups.append((q,F(sg)))
 scale=1<<180
 def rt(q):
  lo=F(math.isqrt(q.numerator*scale**2//q.denominator),scale);hi=lo+F(1,scale)
  assert lo*lo<=q<hi*hi
  return lo,hi
 L=U=F(0)
 for g,z in groups:
  a,b=rt(g);L+=min(a*z,b*z);U+=max(a*z,b*z)
 a,b=rt(F((a1+1)*(a2+1),(b1+1)*(b2+1)));p=rt(a)[0];q=rt(b)[1]
 d,e=rt(F((b1+1)*(a1+1)*(JS[s1]+1)))
 lo,hi=p/e,q/d
 return min(L*lo,L*hi,U*lo,U*hi),max(L*lo,L*hi,U*lo,U*hi),all(z==0 for g,z in groups)
from fractions import Fraction as F
n=zero=0;mx=F(0);mn=F(1);tiny=0
for a1 in range(17):
 for a2 in range(17):
  for s1,s2,k2 in set(OPS):
   for b1 in range(abs(a1-JS[s1]),a1+JS[s1]+1,2):
    for b2 in range(abs(a2-JS[s2]),a2+JS[s2]+1,2):
     if b1>16 or b2>16:continue
     for k1 in range(abs(a1-a2),min(4,a1+a2)+1,2):
      for K in range(abs(k1-k2),min(4,k1+k2)+1,2):
       if not abs(b1-b2)<=K<=b1+b2 or (b1+b2+K)%2:continue
       args=(k1,s1,s2,k2,K,a1,a2,b1,b2);w=recouple(*args);n+=1
       lo,hi,iszero=exact_zero(*args);err=max(abs(F(w)-lo),abs(F(w)-hi));mx=max(mx,err)
       assert err<F(1,10**14),(args,w,lo,hi,err)
       if iszero:
        if w:tiny+=1
        else:zero+=1
       else:
        assert lo*hi>0 and w!=0
        mn=min(mn,abs(F(w)))
print("recouple sector universe a,b<=16 ranks<=4",n,"zero exact",zero,"max directed error",float(mx),"min exact nonzero",float(mn),"tiny cancellation",tiny,flush=True)


# Independent exact mirror-sign radical sum interval check
from fractions import Fraction as F
scale=1<<180
def rt(q):
 i=math.isqrt(q.numerator*scale*scale//q.denominator);return F(i,scale),F(i+1,scale)
for J in range(17):
 for J1 in (J-1,J+1):
  if not 0<=J1<=16:continue
  lo=hi=F(0)
  for s in (1,-1):
   for M in ms(J):
    if abs(M+s)>J1:continue
    a,sa=cgq(J,M,1,s,J1,M+s)
    b,sb=cgq(J1,-M-s,1,s,J,-M)
    if not sa or not sb:continue
    x,y=rt(a*b/F((J1+1)*(J+1)));sign=sa*sb*(-1)**((J1-M-s)//2+(J-M)//2)
    lo+=min(sign*x,sign*y);hi+=max(sign*x,sign*y)
  target=-1 if J1>J else 1
  assert lo<=target<=hi
  assert max(abs(F(mirror_sign(J1,J))-lo),abs(F(mirror_sign(J1,J))-hi))<F(1,10**14)
print("32 mirror-sign interval checks PASS")


# Exact reserve arithmetic from the published full cold log, using outward rounded constants
from fractions import Fraction as F
from itertools import product
from collections import Counter
u=F(1,2**53)
# Number of paths and squared norm of scalar operator basis for actual density expansions.
OPS0=[(0,0,0),(1,1,0),(2,2,0),(1,1,2),(1,0,1),(2,1,1),(0,1,1),(1,2,1),(2,0,0),(0,2,0)]
def paths(n,last):
 cur=[(0,0,F(1))]
 for i in range(n):
  nxt=[]
  for q,k,w in cur:
   for a in (range(10) if i<n-1 else last):
    s1,s2,j=OPS0[a]
    for kk in range(abs(k-j),k+j+1,2):
     nxt.append((q+s1-s2,kk,w*F(kk+1,(k+1)*(j+1))))
  cur=nxt
 return [w for q,k,w in cur if q==k==0]
v4=paths(4,range(10));v3=[8*x for x in paths(3,(6,7))]
assert len(v4)==1764 and len(v3)==40 and min(v4)==F(1,81) and min(v3)>=F(1,81)
print("basis counts/min",len(v4),min(v4),len(v3),min(v3))
# Source max memory2GiB gives at most2^28 binary64 entries per norm, worst naive dot product gamma <3e-8.
gamma=lambda n:n*u/(1-n*u)
assert gamma(16*2**28+4)<F(1,10**6)
# Every path expansion coefficient worst gamma(10000) after at most1764 sums; normalized |v|/sqrt(w)<=2.
# Symmetrization/conjugate and pair partial-trace magnification bounded below.
delta_f=2*1764*gamma(10000)
assert delta_f<F(4,10**9)
# full four-site trace<=16 sqrt; pair trace<=4 and Frobenius partial trace<=4; both sym x may at most double.
delta=F(2,10**7)
assert 2*16*delta_f<delta
# Grouped seam Hamiltonian terms norm sum 4*40 + vertical64 + ring32.
# four/2-site exact density trace norm 1; projected 3-site odd partial-density HS norm<=2, trace<=16.
E_reconstruction=(192*(4*delta+delta**2)+64*(19*delta+delta**2))/32
assert E_reconstruction<F(15,1000000)
# Error of derivative basis coefficients by direct path product and Cauchy, norm bound gross1e6.
# Total e/sqrt(w) across 12 reconstructed density clusters <= 12*sqrt(1764)*eps/2, eps<=2e-5
# (from 1e5 eps² <=32*reported per-site allowance<32e-6).
eps=F(2,100000)
assert 100000*eps**2>32*F(1,1000000)
derivative=4*gamma(10000)*10**6*(12*42*eps/2)/32
assert derivative<F(1,1000000)
# Positive norm/rounding inflation <1+1e-6 at each primitive, <=1000 constitutive stages, and bilinear
# error products. Source allowance inflated by factor16 conservatively.
assert (1+F(1,10**6))**1000<F(1002,1000)
e_upper=F(-713186347,10**9)+F(1,2*10**9)
d_upper=F(8,10**7)
total=e_upper+16*d_upper+F(2,100000)
assert total<F(-7131,10000)
print("additional reconstruction",float(E_reconstruction),"derivative",float(derivative),"outward reserve total",float(total),"strict margin",float(F(-7131,10000)-total))

eta=F(1,10**6)
assert gamma(16*2**28+4)<eta/2 and gamma(561**2*16)<eta/2
assert (1+eta)**37000<F(1038,1000)<16
print("propagation gamma/stage majorant PASS")
