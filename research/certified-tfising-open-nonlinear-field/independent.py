import json,hashlib,base64,zlib,itertools,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
P=Path("qmbl_tfising_field") if Path("qmbl_tfising_field").is_dir() else Path(".")
raw=zlib.decompress(base64.b64decode((P/"rows.json.zlib.base64").read_bytes()))
if (P/"rows.json").is_file(): assert raw==(P/"rows.json").read_bytes()
assert hashlib.sha256(raw).hexdigest()=="fc92275a1be95fedcaecba1b3d975bfff5205fd53b8aee427795d713b03423a0"
S=json.loads(raw)
pts=list(itertools.product(range(2),range(3)))
bonds=[(i,j)for i in range(6)for j in range(i+1,6)if sum(abs(x-y)for x,y in zip(pts[i],pts[j]))==1]
def reduce(h,T,b,record,star=None):
 n=6 if star is None else star+1
 edges=bonds if star is None else [(0,j)for j in range(1,n)]
 D=2**n
 q=math.lcm(h.denominator,b.denominator)
 # construct literal matrix using column bit ordering
 z=np.array([[(-1 if (u>>j)&1 else 1)for j in range(n)]for u in range(D)],dtype=object)
 diag=np.array([q*sum(a[i]*a[j]for i,j in edges)+int(q*b)*sum(a)for a in z],dtype=object)
 x=1/(T*q);M=record["M"]; B=F(len(edges))+n*(h+b)
 v=B/T;R=3**math.ceil(v)*v**(M+1)/math.factorial(M+1)
 assert str(B)==record["B"] and str(R)==record["R"] and R<F(1,10**18)
 assert M==1 or 3**math.ceil(v)*v**M/math.factorial(M)>=F(1,10**18)
 a,c=x.numerator,x.denominator;den=c**M*math.factorial(M)*D
 weights=[a**k*c**(M-k)*(math.factorial(M)//math.factorial(k))for k in range(M+1)]
 A=np.eye(D,dtype=object); Z=weights[0]*D; obs=[0,1]if star is None else[0]
 m=[0]*len(obs);flips=[np.array([u^(1<<j)for u in range(D)])for j in range(n)]
 for k in range(1,M+1):
  Bp=A*diag[None,:]
  for j in range(n): Bp+=int(q*h)*A[:,flips[j]]
  A=Bp;dd=np.diag(A);Z+=weights[k]*sum(dd)
  for i,j in enumerate(obs):m[i]+=weights[k]*sum(dd*z[:,j])
 Z=F(int(Z),den);m=[F(int(x),den)for x in m];assert str(Z)==record["Z"] and list(map(str,m))==record["m_numerators"]
 ans=[]
 for a in m:
  cs=[x/y for x in (a-R,a+R)for y in (Z-R,Z+R)]
  ans.append([max(F(0),min(cs)),min(F(1),max(cs))])
 assert [[str(v)for v in a]for a in ans]==record["intervals"]
 return ans
def upper(h,T,b,k):
 x=h*h+(b+k)**2;D=10**26;a=math.isqrt(x.numerator*D*D//x.denominator);l,u=F(a,D),F(a+1,D)
 assert l*l<=x<=u*u
 y=2*u/T; n=max(30,math.ceil(y)*4)
 while True:
  rem=y**(n+1)/math.factorial(n+1)/(1-y/F(n+2))
  if rem<F(1,10**35):break
  n+=10
 e=sum(y**i/math.factorial(i)for i in range(n+1))+rem
 return min(F(1),(b+k)/l*(e-1)/(e+1))
def fl(x):return F(x.numerator*10**12//x.denominator,10**12)
def ce(x):return -fl(-x)
def geometry(L):
 E={(i,j)for i in range(L*L)for j in range(i+1,L*L)if abs(i//L-j//L)+abs(i%L-j%L)==1}
 assert len(E)==2*L*(L-1)
 a={}
 for name,x in [("corner",(0,0)),("edge",(0,L//2)),("center",(L//2,L//2))]:
  center=x[0]*L+x[1];nbr=[j if i==center else i for i,j in E if center in(i,j)]
  assert len(nbr)=={"corner":2,"edge":3,"center":4}[name] and not any(tuple(sorted((i,j)))in E for i,j in itertools.combinations(nbr,2))
  count=0;types=set()
  for sw,sx,sy,j in itertools.product([0,1],[-1,1],[-1,1],range(6)):
   p=[(x[0]+sx*(r[sw]-pts[j][sw]),x[1]+sy*(r[1-sw]-pts[j][1-sw]))for r in pts]
   if any(not(0<=i<L and 0<=k<L)for i,k in p):continue
   ids=[u*L+v for u,v in p];assert len(set(ids))==6 and ids[j]==center
   assert {(i,j)for i in range(6)for j in range(i+1,6)if tuple(sorted((ids[i],ids[j])))in E}==set(bonds)
   types.add(pts[j][1]==1);count+=1
  a[name]={"degree":len(nbr),"embeddings":count,"local_types":sorted(types)}
 assert a==S["geometry"][str(L)]
 return a
G={L:geometry(L)for L in [11,21]};out=[];comparisons=[];local_count=0
for r in S["local"]:
 h,T,b=map(F,[r["h"],r["T"],r["b"]]);m=reduce(h,T,b,r);stars={k:reduce(h,T,b,r["stars"][str(k)],k)for k in [2,3,4]};local_count+=5
 for L,g in G.items():
  v={}
  for name,gg in g.items():
   low=max(max(m[int(k)][0]for k in gg["local_types"]),stars[gg["degree"]][0][0]);up=upper(h,T,b,gg["degree"])
   v[name]=[str(fl(low)),str(ce(up))]
  rr=next(x for x in S["rows"]if x["L"]==L and x["h"]==str(h)and x["T"]==str(T)and x["b"]==str(b))
  assert v==rr["m"], (L,h,T,b,v,rr)
  out.append(rr)
  for a,c in [("edge","corner"),("center","corner"),("center","edge")]:
   gap=F(v[a][0])-F(v[c][1]);test=next(x for x in S["comparisons"]if x["L"]==L and x["h"]==str(h)and x["T"]==str(T)and x["b"]==str(b)and x["a"]==a and x["bsite"]==c)
   assert str(gap)==test["gap"]and (gap>0)==test["strict"]
   comparisons.append(test)
print(json.dumps({"local_count":local_count,"rows":len(out),"comparisons":len(comparisons),"strict":sum(x["strict"]for x in comparisons),"by_type":{a+"-"+c:sum(x["strict"]for x in comparisons if x["a"]==a and x["bsite"]==c)for a,c in[("edge","corner"),("center","corner"),("center","edge")]},"geometry":G},sort_keys=True))
