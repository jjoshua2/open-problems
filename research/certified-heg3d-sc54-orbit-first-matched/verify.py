from fractions import Fraction as F
from math import isqrt
from itertools import combinations
from collections import Counter
from pathlib import Path
from hashlib import sha256
import gzip,json
import sys
tag=sys.argv[1];name=sys.argv[2];assert tag in ('1','05') and name in ('best','control','equal')
REPS=json.loads("[[0,2,3,4,5,6,7,8,9,10,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,49,59,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,316],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,290],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,296],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,267,268,269,270,271,272,273,274,275,276,277,302],[0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,277,331],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,35,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,322],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,38,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,295],[0,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,59,70,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277],[0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,32,251,252,253,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,308]]")
SET=json.loads("[{\"tag\":\"1\",\"name\":\"best\",\"ix\":[1,2,3,4,5,6,7,8],\"A\":[139799414,166034253,157325616,167166749,154152268,-166782673,-170232121,-156535952],\"E\":0.5486819140894796,\"old_missing\":4,\"old_mismatch\":11726},{\"tag\":\"1\",\"name\":\"control\",\"ix\":[1,9,2,6,3,4,5,7],\"A\":[140413953,126828900,166060971,-166809624,156239319,167191810,153070285,-170378099],\"E\":0.5486981521493938,\"old_missing\":4,\"old_mismatch\":11726},{\"tag\":\"1\",\"name\":\"equal\",\"ix\":[1,2,6,3,4,5,7,10],\"A\":[139799656,166219647,-166737730,157324742,167167491,154151212,-170354258,-156368938],\"E\":0.5486821049584886,\"old_missing\":4,\"old_mismatch\":11726},{\"tag\":\"05\",\"name\":\"best\",\"ix\":[1,2,3,4,5,6,7,8],\"A\":[95496190,104068361,100453074,104577752,99119332,-104338903,-105954799,-100190927],\"E\":3.238086820671633,\"old_missing\":4,\"old_mismatch\":11448},{\"tag\":\"05\",\"name\":\"control\",\"ix\":[1,9,2,6,3,4,5,7],\"A\":[95739681,84010518,104074661,-104345235,100030337,104583672,98697646,-106007758],\"E\":3.2381071827770587,\"old_missing\":4,\"old_mismatch\":11448},{\"tag\":\"05\",\"name\":\"equal\",\"ix\":[1,2,6,3,4,5,7,10],\"A\":[95496230,104139845,-104321329,100452872,104577900,99119087,-106002101,-100131807],\"E\":3.2380869729572628,\"old_missing\":4,\"old_mismatch\":11448}]")
sel=next(x for x in SET if x['tag']==tag and x['name']==name)
R=[dict(rep=REPS[i-1],orbit=48 if i==9 else 96,rank=2)for i in sel['ix']]
AMPS={tag:sel['A']}

P=Path('qmbl_sc_cid38_54/package/n54_c14_12k')
def read(name,sha,zip=False):
 b=(P/name).read_bytes()
 if zip:b=gzip.decompress(b)
 assert sha256(b).hexdigest()==sha
 return b.decode()
old=read('det_basis.txt.gz','4db1d76ad183fc16bb4f8495fd12b8a98e70da3812c3d3955380220bd9883e94',True)
cs=read('coefficients'+tag+'.txt.gz',{'1':'b704d1ca6030bcbe562cbcd4cbfbb0b8c0ad1ff45ea516332b15f71123a73ed1','05':'bee5b291ff8f33029c0bec3dfe050b49509aa8f2515d958adefe42ee17116a92'}[tag],True)
contract=read('contraction'+tag+'.txt',{'1':'0ecbdc79cac0b5dfabc4bafaf87f41acf3693526c9b4a5dc60337f0adcd236d3','05':'d9e8475fcc59505028506a47bd4ac2082008f338526b31ef29bbf1d592f775e5'}[tag])
old=[tuple(map(int,x.split())) for x in old.splitlines()];c=list(map(int,cs.split()))
N=54;K=251;C=14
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
assert len(allnew)==(720 if name=='control' else 768)
def bit(a):return sum(1<<i for i in a)
def occ(d):
 while d:
  t=d&-d;yield t.bit_length()-1;d-=t
def sign(d,i):return (-1)**((d&((1<<i)-1)).bit_count()&1)
def q(a,b):return sum((u-v)**2 for u,v in zip(mom[a],mom[b]))
def ok(os):
 assert len(os)==len(set(os))==N and list(os)==sorted(os) and all(0<=a<2*K for a in os)
 assert sum(sp[i] for i in os)==27 and all(sum(mom[i][j] for i in os)==0 for j in range(3))
for d in old:ok(d)
for d in W['rank']:ok(d)
ob=list(map(bit,old));nb=list(map(bit,W['rank']));b=W['b']
assert len(set(ob+nb))==len(ob)+len(nb)==12001+(720 if name=='control' else 768) and len(c)==12001 and len(b)==len(allnew)
# Verify actual old asymmetry under x/y interchange, leaving all old coeff unchanged.
pp=[idx[(k[i%K][1],k[i%K][0],k[i%K][2])]+K*(i//K)for i in range(2*K)]
refch=act(old[0],pp)[1];oi=dict(zip(old,c));missing=mismatch=0
for d,z in oi.items():
 e,s=act(d,pp)
 missing+=e not in oi
 mismatch+=oi.get(e,0)!=z*s*refch
assert missing==sel['old_missing'] and mismatch==sel['old_mismatch']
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
prior={'1':F('0.5488965682'),'05':F('3.2383750917')}[tag]
assert B[1]<prior
def flo(x):return F((x*10**12).__floor__(),10**12)
def cei(x):return -flo(-x)
print('old',str(flo(A[0])),str(cei(A[1])),'new',str(flo(B[0])),str(cei(B[1])),'gain',str(flo(A[0]-B[1])))
print(json.dumps({'Z':str(Z),'T':str(T),'V':{str(m):str(z)for m,z in sorted(V.items())if z},'cross':cross,'internal':internal,'lower':str(flo(B[0])),'upper':str(cei(B[1])),'strict_gain':str(flo(A[0]-B[1]))},separators=(',',':')))
