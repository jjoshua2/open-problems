import itertools as it, math, hashlib, time, resource, json
import numpy as np
start=time.monotonic()
L=4;N=16
G=list(it.product(range(4),range(2),range(4),range(2))) # x rotation/reflection then y rotation/reflection
idx=lambda x,y:x%4+4*(y%4)
def transform(a,rx,b,ry):
 p=[];s=[]
 for i in range(N):
  x=i%4;y=i//4;xx=3-x if rx else x;yy=3-y if ry else y
  p.append(idx(xx+a,yy+b));s.append((-1)**((yy+b)//4))
 return tuple(p),tuple(s)
sp={g:transform(*g) for g in G}
def wedge(mask,g):
 p,s=sp[g];I=[i for i in range(N) if mask>>i&1];J=[p[i] for i in I]
 t=math.prod(s[i] for i in I)*(-1)**sum(J[i]>J[j] for i in range(len(J)) for j in range(i+1,len(J)))
 return sum(1<<j for j in J),t
# signed hopping graph (same real hopping one-species); physical seams y only
bonds={}
for x,y in it.product(range(4),repeat=2):
 a=idx(x,y)
 for b,z in [(idx(x+1,y),-1),(idx(x,y+1),1 if y==3 else -1)]:
  key=tuple(sorted([a,b]));assert key not in bonds;bonds[key]=z
assert len(bonds)==32
for p,s in sp.values():
 for (a,b),z in bonds.items():assert bonds[tuple(sorted((p[a],p[b])))]==z*s[a]*s[b]
 # determinant and sublattice sign
 assert math.prod(s)*(-1)**sum(p[i]>p[j] for i in range(16) for j in range(i+1,16))==1
def masks(n):return [m for m in range(2**N) if m.bit_count()==n]
chars={}
for n in [7,8,9,10]:
 ms=masks(n);chars[n]=[sum(t for m in ms for v,t in [wedge(m,g)] if v==m) for g in G]
chi=lambda g:(-1)**sum(g)
def dim(p,q,eta=False):return sum(a*b*(chi(g) if eta else 1) for a,b,g in zip(chars[p],chars[q],G))//64
d00=dim(8,8);d10=dim(9,7);d01=dim(9,9,True);d11=dim(10,8,True)
S0eta0=d00-d10-d01+d11
# D4 x D4 irreps. Four real 1D (+/- T,+/- R), one 2D.
irreps=[(i,j) for i in range(5) for j in range(5)]
D=[1]*4+[2]
def ch(i,a,r):
 if i==4:return 0 if r else [2,0,-2,0][a]
 return (-1 if i//2 else 1)**a*(-1 if i%2 else 1)**r
mult={}
for i,j in irreps:
 t=sum(c*ch(i,a,r)*ch(j,b,s) for c,(a,r,b,s) in zip(chars[8],G));assert t>=0 and t%64==0
 mult[i,j]=t//64
assert sum(D[i]*D[j]*m for (i,j),m in mult.items())==12870
assert sum(m*m for m in mult.values())==d00
symdim=sum(m*(m+1)//2 for m in mult.values())
print('signed fixed characters',json.dumps({str(k):v for k,v in chars.items()}))
print('balanced spatial dim',d00,'S_z1',d10,'eta_z1 with staggered char',d01,'both1',d11,'spin0eta0 dim',S0eta0)
print('D4xD4 multiplicities',json.dumps({str(k):v for k,v in mult.items()}))
print('real symmetric invariant coefficient dimension',symdim,'max block',max(mult.values()),'sum cubes',sum(m**3 for m in mult.values()))
# Independently enumerate orbit count by canonical one-species and its stabilizer.
ms=masks(8);ind={m:i for i,m in enumerate(ms)};d=len(ms)
T=np.empty((64,d),dtype=np.int16);sign=np.empty((64,d),dtype=np.int8)
for j,g in enumerate(G):
 for i,m in enumerate(ms):
  v,s=wedge(m,g);T[j,i]=ind[v];sign[j,i]=s
rep=T.min(axis=0);choice=T.argmin(axis=0);assert np.array_equal(rep[rep],rep)
up=np.flatnonzero(rep==np.arange(d));assert len(up)<d
total=0;unsigned=0;stabilizer_dist={};mapbytes=0
for u in up:
 gs=np.flatnonzero(T[:,u]==u)
 k=len(gs);stabilizer_dist[k]=stabilizer_dist.get(k,0)+1
 vrep=T[gs].min(axis=0);vs=np.flatnonzero(vrep==np.arange(d))
 valid=np.all((T[gs]!=np.arange(d)[None,:])|(sign[gs]*sign[gs,u,None]>0),axis=0)
 total+=int(np.sum(valid[vs]));unsigned+=len(vs)
 mapbytes+=d*5
assert total==d00
print('up reps',len(up),'stabilizer dist',stabilizer_dist,'unsigned pairs',unsigned,'sign-compatible',total,'compressed 32bit rep+sign table bytes',len(up)*d*4)
# independent signed CAR hop census for p=8 incl seams, degrees
hcount=0;degrees=[];Hs=[]
for m in ms:
 n=0
 for (a,b),z in bonds.items():
  if ((m>>a)^(m>>b))&1:
   n+=1;hcount+=1
 degrees.append(n)
assert sum(degrees)==hcount
print('one species directed hop count',hcount,'mean degree',hcount/d,'max degree',max(degrees),'2-species full mean',2*hcount/d)
# average undirected orbit reps degree may differ, exact count of all compressed row raw hoppings before cancellation, using rep list
rawrows=0
for u in up:
 gs=np.flatnonzero(T[:,u]==u);vrep=T[gs].min(axis=0);vs=np.flatnonzero(vrep==np.arange(d))
 valid=np.all((T[gs]!=np.arange(d)[None,:])|(sign[gs]*sign[gs,u,None]>0),axis=0)
 good=vs[valid[vs]]
 rawrows+=len(good)*degrees[u]+sum(degrees[v] for v in good)
print('exact compressed row raw hop visits',rawrows,'pre-expanded CSR int32 col+float64 values bytes',rawrows*12+4*(d00+1))
print('elapsed',time.monotonic()-start,'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
# Exact sparse P_11 matrix units for each irrep on disjoint one-species orbits.
# Columns selected over prime; mod-prime rank <= rational rank, equality certified by exact character multiplicities.
def m11(i,a,r):
 return [1,0,-1,0][a] if i==4 else ch(i,a,r)
def pivots(A):
 A=np.array(A,dtype=np.int64)%65521;rows,cols=A.shape;k=0;out=[]
 for j in range(cols):
  z=np.flatnonzero(A[k:,j])
  if len(z)==0:continue
  p=k+int(z[0]);A[[p,k]]=A[[k,p]]
  A[k]=(A[k]*pow(int(A[k,j]),-1,65521))%65521
  if k+1<rows:A[k+1:]=(A[k+1:]-A[k+1:,j,None]*A[k])%65521
  out.append(j);k+=1
  if k==rows:break
 return out
blocks={}
total_terms=0
for i,j in irreps:
 dim=D[i]*D[j];weight=np.array([dim*m11(i,a,r)*m11(j,b,s) for a,r,b,s in G],dtype=np.int64)
 chosen=[];support=0;rank=0
 for u in up:
  orb=np.flatnonzero(rep==u)
  pos={int(v):i for i,v in enumerate(orb)}
  W=np.zeros((len(orb),len(orb)),dtype=np.int64)
  for h,w in enumerate(weight):
   if not w:continue
   for k,v in enumerate(orb):W[pos[int(T[h,v])],k]+=int(w)*sign[h,v]
  assert np.array_equal(W,W.T) and np.array_equal(W@W,64*W)
  sel=pivots(W)
  rank+=len(sel)
  support+=sum(np.count_nonzero(W[:,k]) for k in sel)
  for k in sel:chosen.append(int(orb[k]))
 assert rank==mult[i,j]
 total_terms+=rank*support
 blocks[str((i,j))]={'rank':rank,'selected_support_terms':support,'chosen_indices':chosen}
print('all 25 exact rational matrix-unit ranks verified, 283 orbits each; compression lookup terms for both matrices each',total_terms)
open('projector-bases.json','w').write(json.dumps(blocks,separators=(',',':'),default=int))
print('whole census elapsed',time.monotonic()-start,'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
