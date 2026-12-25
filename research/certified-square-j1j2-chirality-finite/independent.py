import numpy as np,json,itertools as it
from fractions import Fraction as F
from math import lcm
from collections import Counter
D=json.load(open('inputs.json'));R=json.load(open('rows.json'));W=[w for w in range(512) if w.bit_count()==4][::-1];idx={w:i for i,w in enumerate(W)};n=len(W);I=np.eye(n,dtype=np.int64)
# Direct Pauli action: 8χ = Σ εabc σ_i^a σ_j^b σ_k^c. Since one y, strip i and divide by2 to get J=4χ/i.
def chir(tr):
 C=np.zeros((n,n),np.int64)
 for word in W:
  outside=Counter()
  for perm in it.permutations((0,1,2)):
   sign=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));v=word
   for s,t in zip(tr,perm):
    if t==0:v^=1<<s
    elif t==1:sign*=1-2*((word>>s)&1);v^=1<<s
    else:sign*=1-2*((word>>s)&1)
   # all terms preserve total Mz only after grouping; drop matrix elements outside the Mz sector,
   # but independently verify they cancel for this scalar operator.
   if v in idx:C[idx[v],idx[word]]+=sign
   else:outside[v]+=sign
  assert all(v==0 for v in outside.values())
 assert np.all(C%2==0)
 return C//2
# Alternate physical row-major indexing y*3+x (source x*3+y), reversed basis.
pos=list(it.product(range(3),repeat=2));ix={(x,y):y*3+x for x,y in pos}
groups=[[],[],[],[]]
for a,b in it.combinations(pos,2):
 dx,dy=abs(a[0]-b[0]),abs(a[1]-b[1])
 if dx+dy==1:groups[0 if (a[0]==b[0] and a[0] in (0,2))or(a[1]==b[1] and a[1]in(0,2))else 1].append((a,b))
 if dx==dy==1:groups[2 if (1,1) in (a,b) else 3].append((a,b))
Ms=[]
for g in groups:
 H=np.zeros((n,n),np.int64)
 for a,b in g:
  i,j=ix[a],ix[b]
  for w in W:
   f=((w>>i)^(w>>j))&1;k=idx[w];H[k,k]+=1-2*f
   if f:H[idx[w^(1<<i)^(1<<j)],k]+=2
 Ms.append(H)
assert list(map(len,groups))==[8,4,4,4]
ch=['uniform','difference','diag','uniform_stag','diff_stag','uniform_stripe'];C={k:np.zeros_like(I)for k in ch}
for x,y in it.product(range(2),repeat=2):
 a,b,c,d=(x,y),(x+1,y),(x,y+1),(x+1,y+1)
 T=[chir(tuple(ix[q]for q in tri))for tri in [(a,b,d),(a,d,c),(a,b,c),(b,d,c)]]
 C['uniform']+=sum(T);C['difference']+=T[0]+T[1]-T[2]-T[3];C['diag']+=2*(T[0]+T[1])
 C['uniform_stag']+=(-1)**(x+y)*sum(T);C['diff_stag']+=(-1)**(x+y)*(T[0]+T[1]-T[2]-T[3]);C['uniform_stripe']+=(-1)**x*sum(T)
 Q0=[np.max(abs(v)) for v in C.values()];assert max(Q0)<=32
Q={k:-v@v for k,v in C.items()};assert all(np.array_equal(v,-v.T)for v in C.values())
# Independent exact PSD via reverse word ordering and fraction-free congruence.
def pd(A):
 a=A.tolist();den=1;assert A.shape==(126,126)
 for i in range(n):
  p=a[i][i];assert p>0
  for j in range(i+1,n):
   for k in range(j,n):
    v,r=divmod(p*a[j][k]-a[j][i]*a[i][k],den);assert r==0;a[j][k]=a[k][j]=v
  den=p
 return n
pivots=0;U=D['upper'];us={F(r['instance'].split('_')[-1]):F(r['U'])for r in U['rows']if r['instance'].split('_')[-1] in ['0.5','0.52','0.55']};us[F(3,5)]=-F(468234878935,10**12)
assert F(U['NN'])+F(3,5)*F(U['NNN'])<=us[F(3,5)]
thermal=0
for r in R:
 k=r['channel'];g=F(r['geometry'])
 if 'j' not in r:
  d=lcm(g.denominator,4096);X=int(d*g)*I.astype(object)-int(d//4096)*Q[k].astype(object)
 else:
  J=F(r['j']);u,v,lam,c=map(F,[r['u'],r['v'],r['lam'],r['c']]);ws=[u,2-2*u,v,2*J-v]
  # direct physical edge cover for every actual rational candidate
  co=Counter()
  for x,y in it.product(range(8),repeat=2):
   for a,group in zip(ws,groups):
    for r0,r1 in group:co[frozenset((((r0[0]+x)%8,(r0[1]+y)%8),((r1[0]+x)%8,(r1[1]+y)%8)))]+=a
  assert len(co)==256
  for (a,b),w in co.items():
   dx=min((a[0]-b[0])%8,(b[0]-a[0])%8);dy=min((a[1]-b[1])%8,(b[1]-a[1])%8)
   assert w==4*(1 if dx+dy==1 else J)
  d=lcm(*[a.denominator for a in [*(w/16 for w in ws),lam/4096,c]])
  X=sum(int(d*w/16)*h.astype(object)for w,h in zip(ws,Ms))-int(d*lam/4096)*Q[k].astype(object)-int(d*c)*I.astype(object)
  cap=(us[J]-c)/lam;assert cap==F(r['cap']) and cap<g
  for T in [F(1,10),F(1,2),F(1)]:
   val=cap+F(7,10)*T/lam
   assert (str(T)in r['thermal'])==(val<g)
   if val<g:assert F(r['thermal'][str(T)])==val;thermal+=1
 assert np.array_equal(X,X.T);pivots+=pd(X)
 print(k,r.get('j','geometry'),'independent direct Pauli reverse PSD PASS',flush=True)
assert pivots==3780 and thermal==12
# Local triangle identity direct Pauli action full 8-dimensional.
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);A=[X,Y,Z]
chi=sum((-1)**sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))*np.kron(A[p[0]],np.kron(A[p[1]],A[p[2]]))for p in it.permutations(range(3)))/8
H=sum(np.kron(m,np.kron(m,np.eye(2)))+np.kron(m,np.kron(np.eye(2),m))+np.kron(np.eye(2),np.kron(m,m))for m in A)/4
assert np.array_equal(32*chi@chi,3*np.eye(8)-4*H)
L0=F(-506367385731,10**12);L65=F(-511159962745,10**12)
for r in json.load(open('local_rows.json')):
 J,T=F(r['j']),F(r['T']);e=us[J]+F(7,10)*T;D=max(-F(3,2),(L65-e)/(F(13,20)-J));e0=e-(J-F(1,2))*D
 assert F(r['local_square_lower'])==max(F(0),(3-4*e0)/32) and F(r['local_square_upper'])==(3-4*L0)/32
print('all3780 alternate pivots, all12 thermal gains, full local Pauli identity and exact16 local bounds PASS')
