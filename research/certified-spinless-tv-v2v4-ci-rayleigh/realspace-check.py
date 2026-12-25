from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import lcm,isqrt
import json,sys
data=json.load(sys.stdin)
if "packed" in data:
 import base64,struct
 raw=base64.b64decode(data["packed"]);pos=0;rows=[]
 while pos<len(raw):
  n=raw[pos];pos+=1;ids=raw[pos:pos+n];pos+=n
  z=struct.unpack_from("<i",raw,pos)[0];pos+=4
  assert n in (0,2,4,6,8) and len(set(ids))==n and all(i<64 for i in ids)
  s=((1<<32)-1)^sum(1<<i for i in ids);rows.append([format(s,'x'),z])
 assert len(rows)==data["count"] and pos==len(raw)
 data["rows"]=rows
V=data["seed"]["V"];N=64
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def sm(a,k):return a[0]*k,a[1]*k
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
Z=(0,0)
def sum2(xs):
 y=Z
 for x in xs:y=add(y,x)
 return y
def ix(s):
 while s:
  a=s&-s;yield a.bit_length()-1;s^=a
def car(s,rem,ads):
 p=1
 for i in rem:
  assert s>>i&1
  p*=1-2*((s&((1<<i)-1)).bit_count()%2);s^=1<<i
 for i in reversed(ads):
  assert not s>>i&1
  p*=1-2*((s&((1<<i)-1)).bit_count()%2);s^=1<<i
 return s,p
def mo_mom(j):return j//8,j%8
def total(a,b):return ((a//8+b//8)%8,(a%8+b%8)%8)
C2=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)] # 2 cos
def vq(a,c):return add(C2[(a//8-c//8)%8],C2[(a%8-c%8)%8])
def eps(p):return neg(add(C2[p//8],C2[p%8]))
O=[];den=1
for o in data["seed"]["orbital"]:
 x,y=o["k"]; k=x*8+y;q=((x+4)%8)*8+(y+4)%8
 if o["r"] is None:a=b=(F(0),F(1,2))
 else:
  r=F(round(F(o["r"])*10000),10000);a=((1-r*r)/(1+r*r),F(0));b=(2*r/(1+r*r),F(0))
 assert add(mul(a,a),mul(b,b))==(1,0)
 den=lcm(den,*[v.denominator for v in a+b]);O.append([(k,a),(q,b)])
assert len(O)==32 and len({k for orb in O for k,a in orb})==64
O += [[(k,neg(b)),(q,a)] for (k,a),(q,b) in O]
O=[[(p,tuple(int(v*den)for v in a))for p,a in orb]for orb in O]
D=64*den**4
# Common denominator D for K and V integrals.
@lru_cache(None)
def K(a,b):
 return sm(sum2(mul(mul(x,y),eps(p)) for p,x in O[a]for q,y in O[b]if p==q),64*den**2)
@lru_cache(None)
def wedge(a,b):
 assert a<b
 out={}
 for p,x in O[a]:
  for q,y in O[b]:
   if p==q:continue
   key=tuple(sorted((p,q)))
   out[key]=add(out.get(key,Z),sm(mul(x,y),1 if p<q else -1))
 return [(p,q,x)for (p,q),x in out.items()if x!=Z]
@lru_cache(None)
def W(a,b,c,d):
 assert a<b and c<d
 return sm(sum2(mul(mul(x,y),add(vq(p,r),neg(vq(p,s)))) for p,q,x in wedge(a,b) for r,s,y in wedge(c,d) if total(p,q)==total(r,s)),V)
def A(a,b,c,d):
 if a==b or c==d:return Z
 return sm(W(*sorted((a,b)),*sorted((c,d))), (1 if a<b else -1)*(1 if c<d else -1))
def diag(s):
 oc=list(ix(s));assert len(oc)==32
 return add(sum2(K(i,i)for i in oc),sum2(W(i,j,i,j)for i,j in combinations(oc,2)))
def elem(s,t):
 rem=list(ix(t&~s));acs=list(ix(s&~t))
 assert len(rem)==len(acs)
 if len(rem)>2:return Z
 if len(rem)==0:return diag(s)
 dest,sg=car(t,rem,acs);assert dest==s
 if len(rem)==1:
  a=acs[0];c=rem[0]
  return sm(add(K(a,c),sum2(A(a,j,c,j)for j in ix(s&t))),sg)
 return sm(W(*acs,*rem),sg)
# Independent literal periodic real-space CAR pair integrals in Q(sqrt2,i).
# Each orbital amplitude numerator scaled by 2*den*sqrt(N).
def conj(z):return (z[0],neg(z[1]))
def zadd(x,y):return add(x[0],y[0]),add(x[1],y[1])
def zneg(x):return neg(x[0]),neg(x[1])
def zsm(x,k):return sm(x[0],k),sm(x[1],k)
def zmul(x,y):return add(mul(x[0],y[0]),neg(mul(x[1],y[1]))),add(mul(x[0],y[1]),mul(x[1],y[0]))
def zsum(xs):
 y=Z,Z
 for x in xs:y=zadd(y,x)
 return y
@lru_cache(None)
def site(a,i):
 return zsum((mul(x,C2[(p//8*(i//8)+p%8*(i%8))%8]),mul(x,C2[(2-(p//8*(i//8)+p%8*(i%8)))%8]))for p,x in O[a])
ed={tuple(sorted((i,j)))for i in range(N)for j in [((i//8+1)%8)*8+i%8,i//8*8+(i%8+1)%8]}
assert len(ed)==2*N and all(sum(i in e for e in ed)==4 for i in range(N))
for a in range(64):
 for b in [a,(a+32)%64,(a+1)%64]:
  inner=zsum(zmul(conj(site(a,i)),site(b,i))for i in range(N))
  assert inner==((4*den**2*N if a==b else 0,0),Z)
  direct=zneg(zsum(zadd(zmul(conj(site(a,i)),site(b,j)),zmul(conj(site(a,j)),site(b,i)))for i,j in ed))
  assert direct[1]==Z and sm(direct[0],D)==sm(K(a,b),4*den**2*N)
@lru_cache(None)
def psi(a,b,i,j):
 return zadd(zmul(site(a,i),site(b,j)),zneg(zmul(site(a,j),site(b,i))))
# draw nonzero reference-to-double comparisons, diagonal and zero control
tests=[(0,1,0,1),(0,32,0,32),(2,7,4,9)]
for a,b in combinations(range(32,64),2):
 for c,d in combinations(range(32),2):
  if W(a,b,c,d)!=Z:tests.append((a,b,c,d));break
 if len(tests)>=35:break
for a,b,c,d in tests:
 direct=zsum(zmul(conj(psi(a,b,i,j)),psi(c,d,i,j))for i,j in ed)
 assert direct[1]==Z and sm(direct[0],V)==sm(W(a,b,c,d),16*N)
print("direct literal site/Fourier exact orthonormality, kinetic, 35 antisym interaction probes PASS",V)
