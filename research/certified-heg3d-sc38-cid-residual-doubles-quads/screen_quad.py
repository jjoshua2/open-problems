import numpy as np, itertools as it, math, collections, json
from pathlib import Path
from scipy.sparse.linalg import eigsh
N=38;C=14;n=N//2;rs=1
dir=Path('qmbl_sc_cid38_54/n38_c14_12k')
k=sorted([(x,y,z) for x,y,z in it.product(range(-3,4),repeat=3) if x*x+y*y+z*z<=C],key=lambda q:(sum(t*t for t in q),*q));K=len(k);O=2*K
print('K',K,flush=True)
def occ(d): 
 while d:
  t=d&-d;yield t.bit_length()-1;d-=t
def bit(a):return sum(1<<i for i in a)
old=[bit(map(int,l.split())) for l in (dir/'det_basis.txt').read_text().splitlines()];ix={d:i for i,d in enumerate(old)};ref=old[0]
c=np.array(list(map(int,(dir/'coefficients1.txt').read_text().split())),dtype=np.int64);norm=math.sqrt(sum(int(a)**2 for a in c));v=c/norm
mom=[k[i%K] for i in range(O)];sp=[i//K for i in range(O)];kn=[sum(t*t for t in a)for a in mom]
def q(a,b):return sum((u-v)**2 for u,v in zip(mom[a],mom[b]))
def key(a,b):return (sp[a]+sp[b],*(u+v for u,v in zip(mom[a],mom[b])))
def sign(d,i):return (-1)**((d&((1<<i)-1)).bit_count()&1)
G=collections.defaultdict(list);Gsmall=collections.defaultdict(list)
for a in range(O):
 for b in range(a+1,O):
  G[key(a,b)].append((a,b))
  if max(kn[a],kn[b])<=6:Gsmall[key(a,b)].append((a,b))
def links(d,grp):
 for i,j in it.combinations(occ(d),2):
  t=d^(1<<i)^(1<<j);s=sign(d,i)*sign(d^(1<<i),j)
  for a,b in grp[key(i,j)]:
   if t&((1<<a)|(1<<b)):continue
   p=q(a,i) if sp[a]==sp[i] and sp[b]==sp[j] else 0
   r=q(a,j) if sp[a]==sp[j] and sp[b]==sp[i] else 0
   if p==r:continue
   dd=t^(1<<a)^(1<<b)
   sg=s*sign(t,b)*sign(t^(1<<b),a)
   yield dd,p,r,sg
S=(4*math.pi*N/3)**(1/3)*rs
def val(p,r,sg):return sg*((1/p if p else 0)-(1/r if r else 0))/(math.pi*S)
def diag(d):
 o=list(occ(d));return 2*math.pi**2/S**2*sum(kn[a] for a in o)-sum(1/q(a,b)/(math.pi*S) for a,b in it.combinations(o,2) if sp[a]==sp[b])
R=collections.defaultdict(float)
for j in np.argsort(abs(c))[-60:]:
 for d,p,r,sg in links(old[j],Gsmall):
  if d not in ix and (d&~ref).bit_count()>=3:R[d]+=v[j]*val(p,r,sg)
print('external',len(R),flush=True)
E0=.5395675368*N+2.837297479480619*N/(2*S)
rank=sorted(sorted(R,key=lambda d:-abs(R[d]))[:4096],key=lambda d:-abs(R[d])**2/max(.001,diag(d)-E0))[:128]
# exact cross contracted old vector and new-new coefficient groups
gix={d:i for i,d in enumerate(rank)}
cross=[];H=np.zeros((len(rank)+1,len(rank)+1));H[0,0]=E0;newacc=collections.defaultdict(int)
for i,d in enumerate(rank):
 H[i+1,i+1]=diag(d);A=collections.defaultdict(int)
 for dd,p,r,sg in links(d,G):
  if dd in ix:
   z=sg*int(c[ix[dd]])
   if p:A[p]+=z
   if r:A[r]-=z
  elif dd in gix:
   j=gix[dd]
   if i<j:
    H[i+1,j+1]+=val(p,r,sg);H[j+1,i+1]=H[i+1,j+1]
    if p:newacc[(i,j,p)]+=sg
    if r:newacc[(i,j,r)]-=sg
 cross.append(dict(A));H[0,i+1]=H[i+1,0]=sum(a/p for p,a in A.items())/(math.pi*S*norm)
w,z=np.linalg.eigh(H);improvement=(E0-w[0])/N
print('improvement',improvement,'new',w[0]/N-2.837297479480619/(2*S),flush=True)
# integer old multiplier=1e8? old vector integer norm 1e11; scale new coefficients relative to old coeff. choose integer old multiplier1, new coeff ~1e11*z[i]/z[0].
b=[round(float(a/z[0,0])*norm) for a in z[1:,0]]
print(json.dumps({'rank':[list(occ(d)) for d in rank],'b':b,'cross':cross,'newacc':[[*key,v] for key,v in newacc.items()],'improvement':improvement},separators=(',',':')))
