from fractions import Fraction as F
from math import isqrt
from itertools import combinations
from collections import Counter
from pathlib import Path
from hashlib import sha256
import gzip,json
import sys
tag=sys.argv[1];assert tag in ('1','05')
R=json.loads("[{\"rep\":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,251,252,253,254,255,256,257,258,259,260,261,262,263,265,266,267,268,291,305],\"orbit\":96,\"rank\":2},{\"rep\":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,19,251,252,253,254,255,256,257,258,259,260,261,263,264,265,266,267,268,269,307],\"orbit\":96,\"rank\":2},{\"rep\":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,24,26,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,268,269,274,276],\"orbit\":48,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,18,23,24,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,269,276,277],\"orbit\":24,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,18,23,24,251,252,253,254,255,256,257,258,259,261,262,263,264,265,266,267,269,273,277],\"orbit\":48,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,18,23,24,251,252,253,254,255,256,257,258,259,261,262,263,264,265,266,268,269,273,276],\"orbit\":96,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,7,8,9,10,11,14,15,16,17,18,20,21,251,252,253,254,255,256,257,258,259,260,261,263,264,266,267,268,269,274,277],\"orbit\":12,\"rank\":4}]")
AMPS=json.loads("{\"1\":[117099148,-159690630,-54317228,-83280588,82716663,-82641922,-82070553],\"05\":[76606657,-104159991,-28049866,-44689351,44106252,-44083378,-43861264]}")

P=Path('qmbl_sc_cid38_54/package/n38_c14_12k')
def read(name,sha,zip=False):
 b=(P/name).read_bytes()
 if zip:b=gzip.decompress(b)
 assert sha256(b).hexdigest()==sha
 return b.decode()
old=read('det_basis.txt.gz','bf7a8ebc675c44ee4ba6150ba7428b914e61808727e5db7ffd3908b998a90fc9',True)
cs=read('coefficients'+tag+'.txt.gz',{'1':'270de72a77fdc4c58a31b90a640c9aaecf36bb2eb1fdb084b27e3f0ba069def6','05':'09cf48eda2aee10b3952cb9d4bb5a2551af46dad376e3fe5bafa3d749dd89798'}[tag],True)
contract=read('contraction'+tag+'.txt',{'1':'28268516b0a0d38ee240b853065245510923cb3d92edf2f588bc1b6f2e79f40e','05':'9da407cf59260fcd0e10ddbf5129ea9ea5a1e71c46a25042586dbabd75d88398'}[tag])
old=[tuple(map(int,x.split())) for x in old.splitlines()];c=list(map(int,cs.split()))
N=38;K=251;C=14
from itertools import product
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3) if x*x+y*y+z*z<=C],key=lambda q:(sum(a*a for a in q),*q))
assert len(k)==K
mom=[k[i%K] for i in range(2*K)];sp=[i//K for i in range(2*K)];kn=[sum(a*a for a in x)for x in mom]
from itertools import permutations
idx={q:i for i,q in enumerate(k)}
# Exact signed orbital permutations, cubic signed coordinate permutations × exchange spin species.
G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
assert len({tuple(p)for p in G})==96
def act(o,p):
 a=[p[i]for i in o];return tuple(sorted(a)),(-1)**sum(x>y for t,x in enumerate(a)for y in a[t+1:])
ref=old[0];ch=[]
for p in G:
 a,z=act(ref,p);assert a==ref;ch.append(z)
W=dict(rank=[],b=[]);oldset=set(old);allnew=set()
for z,A in zip(R,AMPS[tag]):
 o=z['rep'];orb={}
 for p,s in zip(G,ch):
  y,phase=act(o,p);phase*=s
  assert y not in oldset
  if y in orb:assert orb[y]==phase
  orb[y]=phase
 assert len(orb)==z['orbit'] and all(sum(i%K>=N//2 for i in y)==z['rank']for y in orb) and not set(orb)&allnew
 allnew|=set(orb)
 for y,p in orb.items():W['rank'].append(y);W['b'].append(A*p)
assert len(allnew)==420
def bit(a):return sum(1<<i for i in a)
def occ(d):
 while d:
  t=d&-d;yield t.bit_length()-1;d-=t
def sign(d,i):return (-1)**((d&((1<<i)-1)).bit_count()&1)
def q(a,b):return sum((u-v)**2 for u,v in zip(mom[a],mom[b]))
def ok(os):
 assert len(os)==len(set(os))==N and list(os)==sorted(os) and all(0<=a<2*K for a in os)
 assert sum(sp[i] for i in os)==19 and all(sum(mom[i][j] for i in os)==0 for j in range(3))
for d in old:ok(d)
for d in W['rank']:ok(d)
ob=list(map(bit,old));nb=list(map(bit,W['rank']));b=W['b']
assert len(set(ob+nb))==len(ob)+len(nb)==12421 and len(c)==12001 and len(b)==420
dim,Z,T=map(int,contract.splitlines()[0].split());assert dim==len(ob) and Z==sum(t*t for t in c) and T==sum(t*t*sum(kn[a] for a in os) for os,t in zip(old,c))
V=Counter({int(k):int(v) for k,v in (x.split() for x in contract.splitlines()[1:])})
Zold=Z;Told=T;Vold=V.copy();cross=0;internal=0
def addpair(jc,ic,amp):
 # Compare ordered determinants by XOR, and apply literal right-to-left CAR.
 if (jc^ic).bit_count()!=4:return 0
 i,j=occ(jc&~ic);a,b=occ(ic&~jc)
 if sp[a]+sp[b]!=sp[i]+sp[j] or any(mom[a][s]+mom[b][s]!=mom[i][s]+mom[j][s]for s in range(3)):return 0
 p=q(a,i) if sp[a]==sp[i] and sp[b]==sp[j] else 0
 r=q(a,j) if sp[a]==sp[j] and sp[b]==sp[i] else 0
 if p==r:return 0
 sg=1;d=jc
 for t in (i,j,b,a):sg*=sign(d,t);d^=1<<t
 assert d==ic
 if p:V[p]+=2*amp*sg
 if r:V[r]-=2*amp*sg
 return 1
for j,(d,os,w) in enumerate(zip(nb,W['rank'],b)):
 Z+=w*w;T+=w*w*sum(kn[a] for a in os)
 for a,z in combinations(os,2):
  if sp[a]==sp[z]:V[q(a,z)]-=w*w
 for e,u in zip(ob,c):cross+=addpair(e,d,u*w)
 for i in range(j):internal+=addpair(nb[i],d,b[i]*w)
print('EXACT',len(ob)+len(nb),Z,T,'cross',cross,'internal',internal)
def at(q,n):
 s=sum((-1)**i*q**(2*i+1)/(2*i+1)for i in range(n));t=s+(-1)**n*q**(2*n+1)/(2*n+1);return min(s,t),max(s,t)
a,b=at(F(1,5),40);c,d=at(F(1,239),16);PL,PH=16*a-4*d,16*b-4*c
def sqrt(x):
 M=10**38;l=isqrt(x.numerator*M*M//x.denominator)
 return F(l,M),F(l+1,M)
def cb(x):
 M=10**38;l,h=0,1
 while F(h,M)**3<=x:h*=2
 while h-l>1:
  m=(h+l)//2
  if F(m,M)**3<=x:l=m
  else:h=m
 return F(l,M),F(h,M)
rs={'1':F(1),'05':F(1,2)}[tag]
Llo=cb(4*PL*N/3)[0]*rs;Lhi=cb(4*PH*N/3)[1]*rs
def interval(Z,T,V):
 v=sum(F(z,Z*m)for m,z in V.items()if z)
 a=2*PL*PL*F(T,Z)/Lhi**2
 b=2*PH*PH*F(T,Z)/Llo**2
 vl=min(v/(PL*Llo),v/(PH*Lhi));vh=max(v/(PL*Llo),v/(PH*Lhi))
 return (a+vl)/N+F('-2.837297480')/(2*Llo),(b+vh)/N+F('-2.837297479')/(2*Lhi)
A=interval(Zold,Told,Vold);B=interval(Z,T,V)
assert B[1]<A[0]
prior={'1':F(269765862713,500000000000),'05':F(1609864672817,500000000000)}[tag]
assert B[1]<prior
def flo(x):return F((x*10**12).__floor__(),10**12)
def cei(x):return -flo(-x)
print('old',str(flo(A[0])),str(cei(A[1])),'new',str(flo(B[0])),str(cei(B[1])),'gain',str(flo(A[0]-B[1])))
print(json.dumps({'Z':str(Z),'T':str(T),'V':{str(m):str(z)for m,z in sorted(V.items())if z},'cross':cross,'internal':internal,'lower':str(flo(B[0])),'upper':str(cei(B[1])),'strict_gain':str(flo(A[0]-B[1]))},separators=(',',':')))
