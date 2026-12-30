import numpy as np,itertools as it,math,json,resource,time
from collections import Counter
t0=time.monotonic()
D=16
idx=lambda x,y:x%4+4*(y%4)
def gen(which):
 p=[];s=[]
 for i in range(D):
  x,y=i%4,i//4
  if which=='x': a,b,e=x+1,y,1
  elif which=='y': a,b,e=x,y+1,-1 if y==3 else 1
  elif which=='rx': a,b,e=3-x,y,1
  else: a,b,e=x,3-y,1
  p.append(idx(a,b));s.append(e)
 return tuple(p),tuple(s)
I=(tuple(range(D)),(1,)*D)
def mul(A,B):# A after B
 p,s=A;q,r=B
 return tuple(p[x] for x in q),tuple(r[i]*s[q[i]] for i in range(D))
def powr(A,k):
 z=I
 for _ in range(k):z=mul(A,z)
 return z
T_x,T_y,R_x,R_y=map(gen,['x','y','rx','ry'])
assert powr(T_x,4)==I and powr(T_y,4)==(I[0],(-1,)*D)
assert powr(R_x,2)==I and powr(R_y,2)==I
assert mul(mul(R_x,T_x),R_x)==powr(T_x,3)
assert mul(mul(R_y,T_y),R_y)==(powr(T_y,3)[0],tuple(-x for x in powr(T_y,3)[1]))
G=list(it.product(range(4),range(2),range(4),range(2)))
A={g:mul(mul(powr(T_x,g[0]),powr(R_x,g[1])),mul(powr(T_y,g[2]),powr(R_y,g[3]))) for g in G}
assert len(set(A.values()))==64
def cyclechars(p,s,signed):
 seen=set();poly=[1]+[0]*16
 for i in range(D):
  if i in seen:continue
  k=0;sig=1;j=i
  while j not in seen:
   seen.add(j);k+=1;sig*=s[j];j=p[j]
  assert j==i
  z=(-1)**(k-1)*sig if signed else 1
  for l in range(D,k-1,-1):poly[l]+=z*poly[l-k]
 return poly
C={g:cyclechars(*A[g],True) for g in G};U={g:cyclechars(*A[g],False) for g in G}
for g in G:assert C[g][16]==1
# independent group multiplication modulo central minus I.
for g,h in it.product(G,repeat=2):
 a,r,b,s=g;c,t,d,u=h
 z=((a+(-1)**r*c)%4,r^t,(b+(-1)**s*d)%4,s^u)
 pp,ss=mul(A[g],A[h]);p,q=A[z]
 assert pp==p and (ss==q or ss==tuple(-x for x in q))
# trace signed PA invariance by designated characters; on even-p wedge central sign trivial.
sig=lambda g:(-1)**sum(g)
def projdim(p,q,twist):
 n=sum(C[g][p]*C[g][q]*(sig(g) if twist else 1) for g in G)
 assert n%64==0
 return n//64
z=[projdim(8,8,False),projdim(9,7,False),projdim(9,9,True),projdim(10,8,True)]
assert z==[2591844,2045142,2045142,1609998]
print('weight projection dims',z,'S0eta0',z[0]-z[1]-z[2]+z[3])
assert z[0]-z[1]-z[2]+z[3]==111558
O=sum(U[g][8]**2 for g in G)//64
assert O==2617648
print('unsigned orbit Burnside',O)
def ch(k,a,r):
 if k==4:return 0 if r else (2,0,-2,0)[a]
 return (-1)**((k//2)*a+(k%2)*r)
m={}
for i,j in it.product(range(5),repeat=2):
 n=sum(C[g][8]*ch(i,g[0],g[1])*ch(j,g[2],g[3]) for g in G)
 assert n%64==0 and n>=0
 m[i,j]=n//64
print('multiplicities',m)
assert sum((2 if i==4 else 1)*(2 if j==4 else 1)*v for (i,j),v in m.items())==12870
assert sum(v*v for v in m.values())==z[0]
print('symmetric cone dim',sum(v*(v+1)//2 for v in m.values()),'max',max(m.values()),'cube',sum(v**3 for v in m.values()))
print('signed chars trace poly',json.dumps({str(q):[C[g][q] for g in G] for q in [7,8,9,10]}))
# Bond geometry source and signed automorphisms.
bond={}
for i in range(D):
 x,y=i%4,i//4
 for j,v in [(idx(x+1,y),-1),(idx(x,y+1),1 if y==3 else -1)]:
  bond[tuple(sorted((i,j)))]=v
assert len(bond)==32
for p,s in A.values():
 assert all(bond[tuple(sorted((p[i],p[j])))]==v*s[i]*s[j] for (i,j),v in bond.items())
# Signed wedge vector action built from bit arrays and fixed inversion parity.
ms=np.array([sum(1<<j for j in q) for q in it.combinations(range(16),8)],dtype=np.int32)
ms.sort();look=np.full(2**16,-1,dtype=np.int32);look[ms]=np.arange(len(ms))
occ=((ms[:,None]>>np.arange(D))&1).astype(np.int32)
T=[];sign=[]
for p,s in A.values():
 mask=occ@np.array([1<<i for i in p]);T.append(look[mask])
 par=occ@np.array([v<0 for v in s],dtype=np.int32)
 for i in range(D):
  for j in range(i+1,D):
   if p[i]>p[j]:par+=occ[:,i]*occ[:,j]
 sign.append(1-2*(par%2))
T=np.array(T,dtype=np.int32);sign=np.array(sign,dtype=np.int8)
assert np.min(T)>=0
assert [int(np.sum(sign[h,T[h]==np.arange(len(ms))])) for h in range(64)]==[C[g][8] for g in G]
# Exact down-PH complement sign intertwining in every p=8 mask and group.
eps_par=np.array([(i+(i%4)+(i//4))%2 for i in range(D)],dtype=np.int32)
ph=1-2*((occ@eps_par)%2)
comp=look[(2**16-1)^ms]
assert np.min(comp)>=0
assert np.array_equal(T[:,comp],comp[T])
assert np.array_equal(sign*ph[T],sign[:,comp]*ph[None,:])
print('complete PH complement intertwiner checks',T.size)
rep=T.min(axis=0);up=np.flatnonzero(rep==np.arange(len(ms)))
hist=Counter();c=0;u=0;raw=0
deg=np.zeros(len(ms),dtype=np.int32)
for i,j in bond:deg+=occ[:,i]^occ[:,j]
for a in up:
 ids=np.flatnonzero(T[:,a]==a);hist[len(ids)]+=1
 candidate=T[ids].min(axis=0)==np.arange(len(ms))
 allowed=np.all((T[ids]!=np.arange(len(ms)))|(sign[ids]*sign[ids,a,None]==1),axis=0)
 row=np.flatnonzero(candidate&allowed)
 c+=len(row);u+=int(candidate.sum());raw+=len(row)*int(deg[a])+int(deg[row].sum())
assert c==z[0] and u==O
assert (len(up),int(deg.sum()),int(deg.max()),raw)==(283,219648,32,88473600)
print('orbit and hop counts',len(up),dict(hist),u,c,int(deg.sum()),int(deg.max()),raw)
# Verify fixed exact rational matrix-unit proposed columns as all independent by exact modular elimination, no diagonalization.
path='/tmp/hub_pa16_feas/projector-bases.json'
import os
if os.path.exists(path):
 bases=json.load(open(path))
 for (i,j),rank in m.items():
  a=bases[str((i,j))];chosen=a['chosen_indices'];assert len(set(chosen))==rank==a['rank']
  # Different 2D representation realization: explicit [1,0;-1,0] signs from standard D4 rotation.
  def c11(k,v,r):
   if k!=4:return ch(k,v,r)
   return (1,0,-1,0)[v]
  w=np.array([(2 if i==4 else 1)*(2 if j==4 else 1)*c11(i,g[0],g[1])*c11(j,g[2],g[3]) for g in G],dtype=np.int32)
  support=0
  for a0 in up:
   orb=np.flatnonzero(rep==a0);col=[x for x in chosen if rep[x]==a0]
   if not col:continue
   K=np.zeros((len(orb),len(col)),dtype=np.int64)
   for k,x in enumerate(col):
    np.add.at(K[:,k],np.searchsorted(orb,T[:,x]),w*sign[:,x])
   support+=int(np.count_nonzero(K))
   # Gaussian elimination different prime; column rank sufficient.
   P=65519;K%=P
   for k in range(len(col)):
    v=np.flatnonzero(K[k:,k]);assert v.size
    h=k+int(v[0]);K[[h,k]]=K[[k,h]]
    K[k]=(K[k]*pow(int(K[k,k]),-1,P))%P
    K[k+1:]=(K[k+1:]-K[k+1:,k,None]*K[k])%P
  assert support==a['selected_support_terms']
 print('exact all 25 frozen selected matrix-unit ranks verified alternate prime')
else:print('basis file pending; no basis rank check performed')
print('elapsed',time.monotonic()-t0,'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
