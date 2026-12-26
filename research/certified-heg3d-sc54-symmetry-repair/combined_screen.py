from itertools import product,permutations,combinations
from collections import Counter
from pathlib import Path
import json,math
N=54;K=251;C=14
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=C],key=lambda q:(sum(t*t for t in q),*q))
idx={q:i for i,q in enumerate(k)};G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
def act(o,p):
 a=[p[i]for i in o];return tuple(sorted(a)),(-1)**sum(x>y for i,x in enumerate(a)for y in a[i+1:])
P=Path('qmbl_sc_cid38_54/n54_c14_12k');old=[tuple(map(int,x.split()))for x in (P/'det_basis.txt').read_text().splitlines()];oldset=set(old)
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
N=54
basis=old+sorted(seen-oldset);assert len(basis)==12123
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
# Previous winning eight orbits (disjoint from COMPLETE old closure). Recompute exact signed orbit directions.
REPS=json.loads("[[0,2,3,4,5,6,7,8,9,10,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,49,59,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,316],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,290],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,296],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,267,268,269,270,271,272,273,274,275,276,277,302],[0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,277,331],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,35,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,322],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,38,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,295]]")
O=[]
for rep in REPS:
 orb={}
 for p,z in zip(G,ch):
  a,s=act(rep,p);s*=z
  if a in orb:assert orb[a]==s
  orb[a]=s
 assert len(orb)==96 and not set(orb)&set(basis)
 O.append(orb)
assert sum(len(o)for o in O)==768
Z1=np.array([len(o)for o in O],float);T1=np.array([sum(sum(kn[i]for i in a)for a in o)for o in O],float)
basebits=list(map(bit,basis));extras=[(j,bit(o),s,o)for j,orb in enumerate(O)for o,s in orb.items()]
D1=len(O);V1=np.zeros((D1,D1));cross=np.zeros((D1,len(basis)))
for z,(j,d,s,o)in enumerate(extras):
 V1[j,j]-=sum(1/q(a,b)for a,b in combinations(o,2)if sp[a]==sp[b])
 for i,e in enumerate(basebits):cross[j,i]+=s*pair(e,d)
 for l,e,u,_ in extras[:z]:
  v=s*u*pair(e,d);V1[j,l]+=v;V1[l,j]+=v
results=[]
for tag,rs in [('1',1.),('05',.5)]:
 c=list(map(int,(P/f'coefficients{tag}.txt').read_text().split()));D=dict(zip(old,c));B={}
 for o in orbs:
  a=round(sum(s*D.get(x,0)for x,s in o['entries'])/o['orbit'])
  for x,s in o['entries']:B[x]=a*s
 x=np.array([B[o]for o in old],float);y=np.array([B[o]for o in basis[len(old):]],float)
 L=(4*math.pi*N/3)**(1/3)*rs;xi=-2.837297479480619
 z=x@x+y@y;v=x@(V@x)+2*y@(CROSS@x)+y@(NEW@y);t=(x*x)@T+(y*y)@np.array(NT)
 for name,xx,yy,zz,vv,tt in [('projected',x,y,z,v,t),('original',np.array(c,float),np.zeros(len(nb)),sum(a*a for a in c),np.array(c,float)@(V@np.array(c,float)),(np.array(c,float)**2)@T)]:
  Gnorm=np.sqrt(np.r_[zz,Z1]);M=np.zeros((D1+1,D1+1));M[0,0]=2*math.pi**2*tt/L**2+vv/(math.pi*L);M[1:,1:]=2*math.pi**2*np.diag(T1)/L**2+V1/(math.pi*L)
  M[1:,0]=M[0,1:]=cross@np.r_[xx,yy]/(math.pi*L)
  M=M/(Gnorm[:,None]*Gnorm[None,:]);e,w=np.linalg.eigh(M);v0=w[:,0]/Gnorm;amps=[round(a/v0[0])for a in v0[1:]]
  E=e[0]/N+xi/(2*L)
  print(tag,name,E,amps,flush=True)
  results.append(dict(tag=tag,name=name,E=E,amps=amps))
print(json.dumps(results,separators=(',',':')))
