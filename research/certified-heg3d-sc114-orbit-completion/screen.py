from itertools import product,permutations,combinations
from collections import Counter
from pathlib import Path
import json,math
N=114;K=251;C=14
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=C],key=lambda q:(sum(t*t for t in q),*q))
idx={q:i for i,q in enumerate(k)};G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
def act(o,p):
 a=[p[i]for i in o];return tuple(sorted(a)),(-1)**sum(x>y for i,x in enumerate(a)for y in a[i+1:])
P=Path('qmbl_sc_cid66_114/n114_c14_12k');old=[tuple(map(int,x.split()))for x in (P/'det_basis.txt').read_text().splitlines()];oldset=set(old)
ref=old[0];ch=[]
for p in G:
 a,z=act(ref,p);assert a==ref;ch.append(z)
seen=set();orbs=[];invalid=[]
for o in old:
 if o in seen:continue
 orb={}
 for p,c in zip(G,ch):
  a,z=act(o,p);orb.setdefault(a,set()).add(z*c)
 seen|=orb.keys()
 if any(len(v)!=1 for v in orb.values()):
  invalid.append(list(orb));continue
 orbs.append(dict(rep=o,entries=[(a,next(iter(z)))for a,z in orb.items()],orbit=len(orb),old=len(set(orb)&oldset),rank=sum(i%K>=N//2 for i in o)))
print('orbits',len(orbs),'invalid',len(invalid),'all',len(seen),'added',len(seen-oldset),'invalid old count',sum(len(set(x)&oldset)for x in invalid),flush=True)
print('missing valid',[(x['orbit'],x['old'],x['rank'])for x in orbs if x['orbit']!=x['old']],flush=True)
import numpy as np
from scipy.sparse import coo_matrix
N=114
basis=old+sorted(seen-oldset);assert len(basis)==12109
oldindex={o:i for i,o in enumerate(old)}
def bit(o):return sum(1<<i for i in o)
def sign(d,i):return (-1)**((d&((1<<i)-1)).bit_count()&1)
def occ(d):
 while d:
  t=d&-d;yield t.bit_length()-1;d-=t
mom=[k[i%K]for i in range(2*K)];sp=[i//K for i in range(2*K)];kn=[sum(a*a for a in x)for x in mom]
def q(a,b):return sum((u-v)**2 for u,v in zip(mom[a],mom[b]))
def pair(jc,ic):
 if (jc^ic).bit_count()!=4:return 0.
 i,j=occ(jc&~ic);a,b=occ(ic&~jc)
 if sp[a]+sp[b]!=sp[i]+sp[j] or any(mom[a][s]+mom[b][s]!=mom[i][s]+mom[j][s]for s in range(3)):return 0.
 p=q(a,i)if sp[a]==sp[i]and sp[b]==sp[j]else 0;r=q(a,j)if sp[a]==sp[j]and sp[b]==sp[i]else 0
 if p==r:return 0.
 sg=1;d=jc
 for t in (i,j,b,a):sg*=sign(d,t);d^=1<<t
 assert d==ic
 return sg*((1/p if p else 0)-(1/r if r else 0))
ob=list(map(bit,old));nb=list(map(bit,basis[len(old):]))
rr=np.fromfile(P/'entries_C14.bin',dtype=[("row","<i4"),("col","<i4"),("value","<f8")]);V=coo_matrix((rr['value'],(rr['row'],rr['col'])),shape=(len(old),len(old))).tocsr()
T=np.fromfile(P/'kinetic_C14.bin',dtype='<i4');assert len(T)==len(old)
CROSS=np.zeros((len(nb),len(ob)));NEW=np.zeros((len(nb),len(nb)));NT=[]
for i,d in enumerate(nb):
 o=list(occ(d));NT.append(sum(kn[a]for a in o));NEW[i,i]=-sum(1/q(a,b)for a,b in combinations(o,2)if sp[a]==sp[b])
 for j,e in enumerate(ob):CROSS[i,j]=pair(e,d)
 for j,e in enumerate(nb[:i]):NEW[i,j]=NEW[j,i]=pair(e,d)
for tag,rs in [('1',1.),('05',.5)]:
 c=list(map(int,(P/f'coefficients{tag}.txt').read_text().split()));D=dict(zip(old,c));B={}
 for o in orbs:
  a=sum(s*D.get(x,0)for x,s in o['entries'])/o['orbit']
  a=round(a)
  for x,s in o['entries']:B[x]=a*s
 oldc=np.array(c,dtype=float);proj=np.array([B[x]for x in old],dtype=float);add=np.array([B[x]for x in basis[len(old):]],dtype=float)
 L=(4*math.pi*N/3)**(1/3)*rs;xi=-2.837297479480619
 def energy(x,y):
  z=x@x+y@y;v=x@(V@x)+2*y@(CROSS@x)+y@(NEW@y);t=(x*x)@T+(y*y)@np.array(NT)
  return (2*math.pi**2*t/L**2+v/(math.pi*L))/(N*z)+xi/(2*L)
 print(tag,'old',energy(oldc,np.zeros(len(nb))),'average truncated',energy(proj,np.zeros(len(nb))),'full projected',energy(proj,add),flush=True)
