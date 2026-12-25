# Run this from any directory with exact upstream run.py as argv[1].
import sys,hashlib,pathlib
b=pathlib.Path(sys.argv[1]).read_bytes();assert hashlib.sha256(b).hexdigest()=="ad211ff6eb06665f9ef472239a4140c33e759578ebc8fd5c9a444c91106f4bd3"
s=b.decode();exec(compile(s[:s.index("DATA=")],"frozen_source_prefix","exec"),globals())

import functools,itertools,collections
from sympy.physics.wigner import clebsch_gordan
from sympy import Rational
@functools.lru_cache(None)
def CG(a,m,b,n,c,l):
 return float(clebsch_gordan(Rational(a,2),Rational(b,2),Rational(c,2),Rational(m,2),Rational(n,2),Rational(l,2)))
def alt_cg_check():
 z=0
 for a in range(7):
  for b in range(4):
   for c in range(abs(a-b),a+b+1,2):
    for m in ms(a):
     for n in ms(b):
      l=m+n
      if abs(l)>c:continue
      assert abs(cg(a,m,b,n,c,l)-CG(a,m,b,n,c,l))<1e-14
      z+=1
 print("independent CG exact-symbolic comparisons",z,flush=True)
alt_cg_check()
W=4;N=2
rng=np.random.default_rng(734)
def gen():
 A=[];d={(0,0):1}
 for k in range(2*W):
  inc={}
  for r,m in d.items():
   for s in nxt(r):
    if s[0]<=N:inc.setdefault(s,[]).append((r,m))
  a={};new={}
  for s,rs in inc.items():
   q=sum(m for _,m in rs);D=min(q,3);v=np.linalg.qr(rng.normal(size=(q,D)))[0];new[s]=D;p=0
   for r,m in rs:a[r,s]=v[p:p+m].copy();p+=m
  A.append(a);d=new
 C={r:rng.normal(size=(m,d[N-r[0],r[1]])) for r,m in d.items() if (N-r[0],r[1]) in d}
 return A,C
def expand(P):
 X={(0,0):{(0,0):np.ones(1)}}
 for k,A in enumerate(P.A):
  Y=collections.defaultdict(dict)
  for (l,r),a in A.items():
   if l not in X:continue
   for (f,m),v in X[l].items():
    for z,m1 in IDX[r[0]-l[0]]:
     M=m+m1
     if abs(M)>r[1]:continue
     u=CG(l[1],m,JS[r[0]-l[0]],m1,r[1],M)
     if not u:continue
     ft=f|(z<<(2*k));q=(ft,M)
     w=v@a*u
     if q in Y[r]:Y[r][q]+=w
     else:Y[r][q]=w
  X=Y
 def mirror(f):
  configs=[(f>>(2*k))&3 for k in range(2*W)]
  sign=(-1)**sum((configs[a].bit_count()*configs[b].bit_count())for a in range(2*W)for b in range(a+1,2*W))
  return sum(z<<(2*(2*W-1-k))for k,z in enumerate(configs)),sign
 S=collections.defaultdict(float)
 for r,C in P.C.items():
  s=(N-r[0],r[1])
  for (f,m),a in X[r].items():
   for (g,n),b in X[s].items():
    if m+n:continue
    rev,sg=mirror(g);amp=float(a@C@b)*CG(r[1],m,s[1],n,0,0)*sg
    S[f|(rev<<(4*W))]+=amp
 z=math.sqrt(sum(v*v for v in S.values()));assert abs(z-1)<2e-11
 return {f:v/z for f,v in S.items() if abs(v)>1e-16}
def hop(S,i,j,s):
 a=2*i+s;b=2*j+s;f=(1<<a)|(1<<b);lo=min(a,b);hi=max(a,b);msk=((1<<hi)-1)^((1<<(lo+1))-1)
 return -sum(v*S.get(q^f,0)*(-1)**((q&msk).bit_count())for q,v in S.items() if ((q>>a)^(q>>b))&1)
def energy(S,sites,edges):
 return 8*sum(v*v*sum(((q>>(2*i))&3)==3 for i in sites)for q,v in S.items())+sum(hop(S,i,j,s)for i,j in edges for s in (0,1))
def apply(S,gate,sites,nt):
 # CAR permutation groups selected sites first; sign from actual original->new fermion mode permutation.
 perm=list(sites)+[i for i in range(nt) if i not in sites]
 rank={i:k for k,i in enumerate(perm)}
 inversions=[(i,j)for i in range(nt)for j in range(i+1,nt)if rank[i]>rank[j]]
 def sign(q):return (-1)**sum((((q>>(2*i))&3).bit_count()*((q>>(2*j))&3).bit_count())for i,j in inversions)
 localmask=sum(3<<(2*i)for i in sites)
 cache={};O=collections.defaultdict(float)
 for q,v in S.items():
  a=sum(((q>>(2*i))&3)<<(2*(3-k))for k,i in enumerate(sites));r=q&~localmask
  if a not in cache:cache[a]=[(sum(((int(b)>>(2*(3-k)))&3)<<(2*i)for k,i in enumerate(sites)),gate[b,a])for b in np.flatnonzero(abs(gate[:,a])>1e-16)]
  sg=sign(q)
  for b,w in cache[a]:
   dest=r|b;O[dest]+=v*w*sg*sign(dest)
 return {q:v for q,v in O.items()if abs(v)>1e-16}
for j in range(2):
 A,C=gen();P=Proof(A,C,N,log=lambda *a:None);S=expand(P)
 ex=energy(S,range(W,3*W),[(y*W+x,y*W+(x+1)%W)for y in (1,2)for x in range(W)]+[(W+x,2*W+x)for x in range(W)])
 er,dr=P.rows();assert abs(ex-er)<max(1e-10,dr),(ex,er,dr)
 print("independent literal strip rows",j,ex,er,dr,flush=True)
 # Direct actual 4x8 torus (2 strips), four disjoint 4-site number-conserving gates.
 m=sum(v.shape[1]*(v.shape[1]-1)//2 for v in sectors().values());G=[gate(rng.normal(size=m)*.15)for _ in range(W//2)]
 nt=8*W;Q={a|(b<<(8*W)):v*w for a,v in S.items()for b,w in S.items()}
 assert all((q&sum(1<<(2*i) for i in range(nt))).bit_count()==N and (q&sum(2<<(2*i)for i in range(nt))).bit_count()==N for q in Q)
 for row in (3,7):
  for p,g in enumerate(G):
   c=2*p;sites=(row*W+c,row*W+c+1,((row+1)%8)*W+c,((row+1)%8)*W+c+1)
   Q=apply(Q,g,sites,nt)
 z=sum(v*v for v in Q.values());assert abs(z-1)<1e-9
 edges=[(y*W+x,y*W+(x+1)%W) for y in range(8)for x in range(W)]+[(y*W+x,((y+1)%8)*W+x)for y in range(8)for x in range(W)]
 exact=energy(Q,range(nt),edges)/nt
 es,ds,_=seam_energy(G,P);val=(er+es)/(4*W)
 assert abs(exact-val)<max(1e-9,(dr+ds)/(4*W)),(exact,val,dr,ds)
 print("independent literal both periodic seams",j,len(Q),exact,val,"claimed err",(dr+ds)/(4*W),flush=True)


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
 from decimal import Decimal,localcontext
 with localcontext() as ctx:
  ctx.prec=70
  dec=lambda f:Decimal(f.numerator)/Decimal(f.denominator)
  x=sum((dec(g).sqrt()*dec(z)for g,z in groups),Decimal(0))
  fac=(Decimal((a1+1)*(a2+1))/Decimal((b1+1)*(b2+1))).sqrt().sqrt()
  denom=Decimal((b1+1)*(a1+1)*(JS[s1]+1)).sqrt()
  return x*fac/denom
from fractions import Fraction as F
n=zero=0;mx=0.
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
       q=exact_zero(*args);err=abs(float(q)-w);mx=max(mx,err)
       assert err<1e-14,(args,w,q,err)
       if w==0:
        assert q==0,args
        zero+=1
print("recouple sector universe a,b<=16 ranks<=4",n,"zero exact",zero,"max error",mx,flush=True)
