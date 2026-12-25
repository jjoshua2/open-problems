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
B=[int(s,16)for s,z in data["rows"]];v=[z for s,z in data["rows"]]
base=(1<<32)-1;assert B[0]==base and len(set(B))==len(B) and all(s.bit_count()==32 for s in B)
n=len(B);norm=sum(z*z for z in v);tot=Z
for s,z in zip(B,v):tot=add(tot,sm(diag(s),z*z))
# Exact direct lower triangle; no screening, including higher excitations.
nz=0;num_pairs=0
for i in range(n):
 s=B[i]
 for j in range(i):
  t=B[j]
  if (s^t).bit_count()>4:continue
  num_pairs+=1
  a=elem(s,t)
  assert a==elem(t,s)
  if a!=Z:nz+=1;tot=add(tot,sm(a,2*v[i]*v[j]))
# exact interval over sqrt2
q=10**60;s=isqrt(2*q*q);lo=F(s,q);hi=F(s+1,q);denE=D*norm*N
a,b=tot
elo=(a+b*(lo if b>=0 else hi))/denE;ehi=(a+b*(hi if b>=0 else lo))/denE
scale=10**11;u=F(-((-ehi*scale).numerator//(-ehi*scale).denominator),scale)
assert ehi<=u
print(json.dumps({"V":V,"basis":n,"pairs":num_pairs,"nonzero_offdiag":nz,"den_O":str(den),"norm":str(norm),"a":str(a),"b":str(b),"D":str(D),"U":str(u),"E":float(ehi),"Ebase":float((diag(base)[0]+F(s,q)*diag(base)[1])/(D*N))}))
