import numpy as np, itertools as it, math, collections, json
from pathlib import Path
from scipy.sparse.linalg import eigsh
N=54;C=14;n=N//2;rs=1
dir=Path('qmbl_sc_cid38_54/n54_c14_12k')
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
for j in np.argsort(abs(c))[-40:]:
 for d,p,r,sg in links(old[j],Gsmall):
  if d not in ix:R[d]+=v[j]*val(p,r,sg)
print('external',len(R),flush=True)
E0=.5488965683*N+2.837297479480619*N/(2*S)
# Orbit-first and matched individual-first. Proposal only.
idx={q:i for i,q in enumerate(k)}
G=[]
for perm in it.permutations(range(3)):
 for signs in it.product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
def act(d,p):
 a=[p[i]for i in occ(d)];return bit(a),(-1)**sum(x>y for j,x in enumerate(a)for y in a[j+1:])
ch=[act(ref,p)[1]for p in G];assert all(act(ref,p)[0]==ref for p in G)
seen=set();orbs=[]
tops=sorted(R,key=lambda d:-abs(R[d]))[:4096]
for d in tops:
 if d in seen:continue
 orb={};valid=True
 for p,s in zip(G,ch):
  dd,z=act(d,p);z*=s
  if dd in ix:valid=False
  if dd in orb and orb[dd]!=z:valid=False
  orb[dd]=z
 seen.update(orb)
 if not valid:continue
 de=max(.001,diag(d)-E0)
 score=sum(s*R.get(dd,0.)for dd,s in orb.items())**2/(len(orb)*de)
 individual=max(R.get(dd,0.)**2 for dd in orb)/de
 orbs.append(dict(rep=list(occ(d)),entries=[(list(occ(dd)),s)for dd,s in orb.items()],orbit=len(orb),rank=(d&~ref).bit_count(),score=score,individual=individual))
 if len(orbs)>=64:break
best=sorted(orbs,key=lambda x:-x['score'])[:8];control=sorted(orbs,key=lambda x:-x['individual'])[:8]
print(json.dumps({'candidates':[{k:v for k,v in o.items()if k!='entries'}for o in orbs],'best':[x['rep']for x in best],'control':[x['rep']for x in control]},separators=(',',':')))
