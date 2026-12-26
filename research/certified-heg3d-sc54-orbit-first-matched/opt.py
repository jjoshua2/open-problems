from fractions import Fraction as F
from collections import Counter
from itertools import combinations,product
from pathlib import Path
import math,json,numpy as np
REPS=json.loads("[[0,2,3,4,5,6,7,8,9,10,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,49,59,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,316],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,290],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,62,251,252,253,254,255,256,257,258,259,260,261,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,296],[0,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,267,268,269,270,271,272,273,274,275,276,277,302],[0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,63,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,277,331],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,35,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,271,272,273,274,275,276,277,322],[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,38,251,252,253,254,255,256,257,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,295],[0,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,59,70,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277],[0,1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,32,251,252,253,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,308]]")
SETS=json.loads("{\"best\":[1,2,3,4,5,6,7,8],\"control\":[1,9,2,6,3,4,5,7],\"equal\":[1,2,6,3,4,5,7,10]}")
N=54;K=251;C=14
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=C],key=lambda q:(sum(a*a for a in q),*q))
mom=[k[i%K]for i in range(2*K)];sp=[i//K for i in range(2*K)];kn=[sum(a*a for a in q)for q in mom]
def bit(o):return sum(1<<i for i in o)
def occ(d):
 while d:
  t=d&-d;yield t.bit_length()-1;d-=t
def sign(d,i):return (-1)**((d&((1<<i)-1)).bit_count()&1)
def q(a,b):return sum((u-v)**2 for u,v in zip(mom[a],mom[b]))
P=Path('qmbl_sc_cid38_54/n54_c14_12k')
old=[tuple(map(int,x.split()))for x in (P/'det_basis.txt').read_text().splitlines()];ob=list(map(bit,old))
# Complete group on union of selected orbit representatives; exact signs.
from itertools import permutations
idx={q:i for i,q in enumerate(k)};G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
def act(o,p):
 a=[p[i]for i in o];return tuple(sorted(a)),(-1)**sum(x>y for j,x in enumerate(a)for y in a[j+1:])
ch=[]
for p in G:
 a,z=act(old[0],p);assert a==old[0];ch.append(z)
O=[];oldset=set(old);allnew=set()
for rep in REPS:
 orb={}
 for p,z in zip(G,ch):
  a,s=act(rep,p);s*=z
  assert a not in oldset and a not in allnew
  if a in orb:assert orb[a]==s
  orb[a]=s
 allnew.update(orb)
 O.append(dict(rep=rep,entries=list(orb.items()),orbit=len(orb)))
nb=[(j,bit(o),s,o)for j,x in enumerate(O,1)for o,s in x['entries']]
assert len(set(ob+[d for j,d,s,o in nb]))==len(ob)+len(nb)
D=len(O)+1; Z=[0]+[len(x['entries'])for x in O];T=[0]+[sum(sum(kn[i]for i in o)for o,s in x['entries'])for x in O]
def pair(jc,ic):
 if (jc^ic).bit_count()!=4:return
 i,j=occ(jc&~ic);a,b=occ(ic&~jc)
 if sp[a]+sp[b]!=sp[i]+sp[j] or any(mom[a][s]+mom[b][s]!=mom[i][s]+mom[j][s]for s in range(3)):return
 p=q(a,i)if sp[a]==sp[i]and sp[b]==sp[j]else 0;r=q(a,j)if sp[a]==sp[j]and sp[b]==sp[i]else 0
 if p==r:return
 sg=1;d=jc
 for t in (i,j,b,a):sg*=sign(d,t);d^=1<<t
 assert d==ic
 return p,r,sg
V=[[F(0)for j in range(D)]for i in range(D)]
for j,d,s,o in nb:
 V[j][j]-=sum(F(1,q(a,b))for a,b in combinations(o,2)if sp[a]==sp[b])
# build rational interactions of symmetric orbit subspace; cross lists reusable both densities
cross=[]
for j,d,s,o in nb:
 for i,e in enumerate(ob):
  w=pair(e,d)
  if w:
   p,r,sg=w;cross.append((j,i,s*sg*((F(1,p)if p else 0)-(F(1,r)if r else 0))))
for t,(j,d,s,o)in enumerate(nb):
 for l,e,u,_ in nb[:t]:
  w=pair(e,d)
  if w:
   p,r,sg=w;v=s*u*sg*((F(1,p)if p else 0)-(F(1,r)if r else 0))
   V[j][l]+=v;V[l][j]+=v
print('cross',len(cross),'new support',len(nb),flush=True)
results=[]
for tag,rs in [('1',1.),('05',.5)]:
 cs=list(map(int,(P/f'coefficients{tag}.txt').read_text().split()))
 # Exact old asymmetric control on coordinate x/y swap, a real group generator.
 pp=[idx[(k[i%K][1],k[i%K][0],k[i%K][2])]+K*(i//K)for i in range(2*K)]
 refch=act(old[0],pp)[1];oi={d:c for d,c in zip(old,cs)}
 mismatch=missing=0
 for d,z in oi.items():
  e,s=act(d,pp)
  if e not in oi:missing+=1
  if oi.get(e,0)!=z*s*refch:mismatch+=1
 print(tag,'old generator missing',missing,'mismatches',mismatch,flush=True)
 dim,z0,t0=map(int,(P/f'contraction{tag}.txt').read_text().splitlines()[0].split())
 Z[0]=z0;T[0]=t0;V[0][0]=sum(F(int(a),int(s))for s,a in (l.split()for l in (P/f'contraction{tag}.txt').read_text().splitlines()[1:]))
 for j in range(1,D):V[j][0]=V[0][j]=F(0)
 for j,i,s in cross:V[j][0]+=cs[i]*s;V[0][j]+=cs[i]*s
 L=(4*math.pi*N/3)**(1/3)*rs;S=np.sqrt(np.array(Z,dtype=float));H=np.array([[float(x)for x in row]for row in V])/(math.pi*L);H+=np.diag(np.array(T,dtype=float)*2*math.pi**2/L**2);H=H/(S[:,None]*S[None,:])
 for name,ss in SETS.items():
  ix=[0]+ss;h=H[np.ix_(ix,ix)];ev,U=np.linalg.eigh(h);vec=U[:,0]/S[ix];A=[round(x/vec[0])for x in vec[1:]]
  assert all(abs(x)<10**12 for x in A)
  E=ev[0]/N-2.837297479480619/(2*L)
  print(tag,name,'E',E,'improvement',(H[0,0]-ev[0])/N,'A',A,flush=True)
  results.append(dict(tag=tag,name=name,ix=ss,A=A,E=E,old_missing=missing,old_mismatch=mismatch))
print(json.dumps(results,separators=(',',':')))
