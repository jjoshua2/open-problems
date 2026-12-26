from fractions import Fraction as F
from math import isqrt
from itertools import combinations
from collections import Counter
from pathlib import Path
from hashlib import sha256
import gzip,json
import sys
tag=sys.argv[1];assert tag in ('0.5','0.1')
R=json.loads("[{\"rep\":[0,1,2,3,4,5,6,7,18,197,198,199,200,201,203,204,209,210],\"orbit\":16,\"rank\":3},{\"rep\":[0,1,2,3,4,5,6,7,18,197,198,199,200,201,203,205,210,220],\"orbit\":16,\"rank\":3},{\"rep\":[0,1,2,3,4,5,6,7,24,197,198,199,200,201,202,205,211,214],\"orbit\":8,\"rank\":3},{\"rep\":[0,1,2,3,4,5,6,7,24,197,198,200,201,202,204,205,207,211],\"orbit\":16,\"rank\":3},{\"rep\":[0,1,2,3,4,5,6,17,18,197,198,199,200,201,202,203,214,215],\"orbit\":4,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,17,18,197,198,199,200,201,202,205,213,214],\"orbit\":16,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,17,18,197,198,199,201,202,203,205,208,214],\"orbit\":16,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,17,18,197,198,201,202,203,204,205,207,208],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,19,20,197,198,199,200,201,204,205,210,211],\"orbit\":4,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,19,20,197,199,200,201,202,204,205,206,211],\"orbit\":16,\"rank\":4},{\"rep\":[0,1,2,3,4,5,6,19,20,198,199,200,201,202,203,204,205,206],\"orbit\":8,\"rank\":3},{\"rep\":[0,1,2,3,4,5,7,14,20,197,199,200,201,202,203,205,206,216],\"orbit\":16,\"rank\":4},{\"rep\":[0,1,2,3,4,5,8,9,10,197,198,199,200,201,202,205,208,209],\"orbit\":4,\"rank\":4},{\"rep\":[0,1,2,3,4,5,8,14,19,197,198,199,200,201,202,205,211,216],\"orbit\":4,\"rank\":4},{\"rep\":[0,1,2,3,4,5,8,14,19,197,198,199,200,201,203,204,210,217],\"orbit\":4,\"rank\":4},{\"rep\":[0,1,2,3,4,5,8,14,19,197,198,199,200,202,204,205,209,211],\"orbit\":16,\"rank\":4},{\"rep\":[0,1,2,3,4,5,8,14,19,197,198,199,200,203,204,205,209,210],\"orbit\":16,\"rank\":4},{\"rep\":[0,1,2,3,4,5,8,14,19,197,199,200,202,203,204,205,206,209],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,5,6,7,12,19,197,199,200,201,203,204,205,206,211],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,5,6,7,12,20,197,199,200,201,202,204,205,206,211],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,5,6,7,12,20,197,199,200,201,203,204,205,206,210],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,5,7,8,12,14,197,198,199,200,202,204,205,209,211],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,5,7,8,12,14,197,198,199,200,203,204,205,209,210],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,5,7,8,12,14,197,199,200,201,202,203,204,206,217],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,5,7,8,12,14,197,199,200,201,202,203,205,206,216],\"orbit\":8,\"rank\":4},{\"rep\":[0,1,2,3,5,7,8,12,14,197,199,200,202,203,204,205,206,209],\"orbit\":16,\"rank\":4}]")
AMPS=json.loads("{\"0.5\":[89572061,79574255,-99250990,70167096,-81968764,-74367604,75097046,-80633976,-114683217,-103709817,74966714,-72439067,-118195096,-76450834,-78055825,73834875,-76490719,-75137269,-81001507,133054936,-128538980,-80516891,74863649,75015698,-78383763,73846622],\"0.1\":[7138638,5705955,-6830706,4882262,-5683809,-5343195,5291260,-5662039,-8006052,-7278856,5332372,-5240877,-9001051,-5695848,-5522186,5369820,-5420194,-5363403,-5537219,9155597,-9252778,-5695494,5321440,5315968,-5678914,5263945]}")

P=Path('qmbl_heg2d_cid/package/n18_c64')
def read(name,sha,zip=False):
 b=(P/name).read_bytes()
 if zip:b=gzip.decompress(b)
 assert sha256(b).hexdigest()==sha
 return b.decode()
old=read('det_basis.txt.gz','60dab3f95bbb6defcdc3534a4331f96abbb5c88fd5a60be4132bc9fc0c21460c',True)
cs=read('coefficients'+tag+'.txt.gz',{'0.5':'c3987858848f48ba43d29cc8d2d62538130184433cc8745c160de98d3d7184ac','0.1':'bcf25cffab313851f7698114830e3e25d5f0dad9760d33f146c4efd72af325bd'}[tag],True)
contract=read('contraction'+tag+'.txt',{'0.5':'926792edcc925fa74e7f3cdbf2c4beac3c9c96724044db19a5578c8acc1f9d8a','0.1':'f175f3da34d09290645d32ac106ceaa8d13fa779b8a8360c82679b501acba0fa'}[tag])
old=[tuple(map(int,x.split())) for x in old.splitlines()];c=list(map(int,cs.split()))
N=18;K=197;C=64
k=sorted([(x,y) for x in range(-8,9) for y in range(-8,9) if x*x+y*y<=C],key=lambda q:(q[0]**2+q[1]**2,*q))
assert len(k)==K
mom=[k[i%K] for i in range(2*K)];sp=[i//K for i in range(2*K)];kn=[x*x+y*y for x,y in mom]
from itertools import product
from itertools import permutations
idx={q:i for i,q in enumerate(k)}
# Exact signed orbital permutations, cubic signed coordinate permutations × exchange spin species.
G=[]
for perm in permutations(range(2)):
 for signs in product((-1,1),repeat=2):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
assert len({tuple(p)for p in G})==16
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
assert len(allnew)==268
def bit(a):return sum(1<<i for i in a)
def occ(d):
 while d:
  t=d&-d;yield t.bit_length()-1;d-=t
def sign(d,i):return (-1)**((d&((1<<i)-1)).bit_count()&1)
def q(a,b):return (mom[a][0]-mom[b][0])**2+(mom[a][1]-mom[b][1])**2
def ok(os):
 assert len(os)==len(set(os))==N and list(os)==sorted(os) and all(0<=a<2*K for a in os)
 assert sum(sp[i] for i in os)==9 and sum(mom[i][0] for i in os)==sum(mom[i][1] for i in os)==0
for d in old:ok(d)
for d in W['rank']:ok(d)
ob=list(map(bit,old));nb=list(map(bit,W['rank']));b=W['b']
assert len(set(ob+nb))==len(ob)+len(nb)==12269 and len(c)==12001 and len(b)==268
dim,Z,T=map(int,contract.splitlines()[0].split());assert dim==len(ob) and Z==sum(t*t for t in c) and T==sum(t*t*sum(kn[a] for a in os) for os,t in zip(old,c))
V=Counter({int(k):int(v) for k,v in (x.split() for x in contract.splitlines()[1:])})
Zold=Z;Told=T;Vold=V.copy();cross=0;internal=0
def addpair(jc,ic,amp):
 # Compare ordered determinants by XOR, and apply literal right-to-left CAR.
 if (jc^ic).bit_count()!=4:return 0
 i,j=occ(jc&~ic);a,b=occ(ic&~jc)
 if (sp[a]+sp[b],mom[a][0]+mom[b][0],mom[a][1]+mom[b][1])!=(sp[i]+sp[j],mom[i][0]+mom[j][0],mom[i][1]+mom[j][1]):return 0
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
rs=F(tag);Llo=sqrt(PL*N)[0]*rs;Lhi=sqrt(PH*N)[1]*rs
def interval(Z,T,V):
 vl=vh=F()
 for m,z in V.items():
  if not z:continue
  assert m>0
  lo,hi=sqrt(F(m));vl+=min(F(z,Z)/lo,F(z,Z)/hi);vh+=max(F(z,Z)/lo,F(z,Z)/hi)
 # coefficient 2π²/L²=8π/N exactly.
 kl,kh=F(2,N)/rs**2*PL*T/Z,F(2,N)/rs**2*PH*T/Z
 el=(kl+min(vl/Llo,vl/Lhi))/N+min(F('-3.900264921')/(2*Llo),F('-3.900264921')/(2*Lhi))
 eh=(kh+max(vh/Llo,vh/Lhi))/N+max(F('-3.900264919')/(2*Llo),F('-3.900264919')/(2*Lhi))
 return el,eh
A=interval(Zold,Told,Vold);B=interval(Z,T,V)
assert B[1]<A[0]
prior={'0.5':F(253778859107,500000000000),'0.1':F(20069373337401,500000000000)}[tag]
assert B[1]<prior
def flo(x):return F((x*10**12).__floor__(),10**12)
def cei(x):return -flo(-x)
print('old',str(flo(A[0])),str(cei(A[1])),'new',str(flo(B[0])),str(cei(B[1])),'gain',str(flo(A[0]-B[1])))
print(json.dumps({'Z':str(Z),'T':str(T),'V':{str(m):str(z)for m,z in sorted(V.items())if z},'cross':cross,'internal':internal,'lower':str(flo(B[0])),'upper':str(cei(B[1])),'strict_gain':str(flo(A[0]-B[1]))},separators=(',',':')))
