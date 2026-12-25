# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter
from fractions import Fraction as F
from math import isqrt
import sympy as sp
from math import comb
def opengeom(L,M,cyl):
 cells=list(product(range(L),range(M)));N=len(cells);idx={p:i for i,p in enumerate(cells)}
 def key(x,y):return (x,y%M) if cyl else (x,y)
 E=[]
 for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0))):
  for x,y in reversed(cells):
   z=key(x-dx,y-dy)
   if z in idx:E.append((idx[x,y],idx[z],c))
 assert len({(a,b)for a,b,c in E})==len(E)
 adj=[[]for _ in range(2*N)]
 for i,(a,b,c)in enumerate(E):adj[a].append((N+b,i));adj[N+b].append((a,i))
 seen={0};q=deque([0]);tree=set()
 while q:
  i=q.popleft()
  for j,k in adj[i]:
   if j not in seen:seen.add(j);q.append(j);tree.add(k)
 assert len(seen)==2*N and len(tree)==2*N-1
 ch=[i for i in range(len(E))if i not in tree];pos={k:i for i,k in enumerate(ch)}
 ei={(a,b):j for j,(a,b,c)in enumerate(E)};faces=[]
 for x,y in cells:
  AA=[key(x,y),key(x-1,y+1),key(x,y+1)]
  BB=[key(x-1,y),key(x-1,y+1),key(x,y)]
  if not all(z in idx for z in AA+BB):continue
  A=[idx[z]for z in AA];B=[idx[z]for z in BB]
  edges=[ei[A[i],B[i]]for i in range(3)]+[ei[A[(i+1)%3],B[i]]for i in range(3)]
  assert len(set(edges))==6
  faces.append(edges)
 fp=[sum(1<<pos[j]for j in face if j in pos)for face in faces]
 piv={}
 for x in fp:
  while x:
   k=x.bit_length()-1
   if k in piv:x^=piv[k]
   else:piv[k]=x;break
 assert len(piv)==len(faces) and len(ch)==len(faces)+int(cyl)
 assert 3*2*N-2*len(E)>0 and (3*2*N-2*len(E))%2==0
 return N,E,ch,faces,fp,adj
# Independent Clifford bitmask multiplication. A monomial i^p product gamma indices ascending.
def mul(a,b):
 p,x=a;q,y=b
 sign=0
 while x:
  t=x&-x;sign^=((y&(t-1)).bit_count()&1);x^=t
 return ((p+q+2*sign)%4,a[1]^b[1])
def g(i):return (0,1<<i)
def seq(v,p=0):
 a=(p,0)
 for i in v:a=mul(a,g(i))
 return a
def D(i):return seq(range(4*i,4*i+4))
def P(i,c):return seq((4*i+c,4*i+3),1)
def U(a,b,c):return seq((4*a+c,4*b+c),1)
def C(a,b):return seq((4*a+3,4*b+3),1)
for L,M,cyl in ((5,5,False),(7,7,False),(11,11,False),(6,6,True)):
 n,E,ch,faces,fp,adj=opengeom(L,M,cyl);N=2*n
 used=set();G=(0,0);Mprod=(0,0);DD=(0,0)
 for a,b,c in E:
  b+=n;assert (a,c)not in used and (b,c)not in used;used.update(((a,c),(b,c)))
  u=U(a,b,c);G=mul(G,u);assert mul(P(a,c),P(b,c))==mul((2,0),mul(u,C(a,b)))
 for p in faces:
  W=Dprod=Uprod=(0,0);active={}
  for j in p:
   a,b,c=E[j];b+=n;Uprod=mul(Uprod,U(a,b,c));active.setdefault(a,set()).add(c);active.setdefault(b,set()).add(c)
  assert len(active)==6
  for a,c in active.items():
   k,=set(range(3))-c;W=mul(W,P(a,k));Dprod=mul(Dprod,D(a))
  assert mul(W,Dprod)==Uprod
 dangling=[4*i+c for i in range(N)for c in range(3)if (i,c)not in used]
 assert len(dangling)==3*N-2*len(E) and len(dangling)%2==0 and dangling
 dg=(0,0)
 for i in range(0,len(dangling),2):dg=mul(dg,seq(dangling[i:i+2],1))
 for i in range(n):Mprod=mul(Mprod,C(i,n+i))
 for i in range(N):DD=mul(DD,D(i))
 q=mul(mul(G,dg),Mprod);assert q[1]==DD[1] and (q[0]-DD[0])%2==0
 print('open/cyl',L,M,cyl,'dangling Majoranas',len(dangling),'global D sign',(-1)**((q[0]-DD[0])//2),'all bond/plaquette complete pairing PASS')
# Full small spin-spectrum calibration of dangling degeneracy and sign.
from scipy.linalg import eigvalsh
n,E,ch,faces,fp,adj=opengeom(2,2,False);N=2*n;d=3*N-2*len(E);degen=1<<(d//2-1)
for J in (-1,1):
 H=np.zeros((1<<N,1<<N))
 for x in range(1<<N):
  for a,b,c in E:
   b+=n;f=(x>>a)&1;g=(x>>b)&1
   if c==2:H[x,x]+=J*(1-2*f)*(1-2*g)
   else:H[x^(1<<a)^(1<<b),x]+=J*(1 if c==0 else -(1-2*f)*(1-2*g))
 e=eigvalsh(H);z=[]
 for bit in range(1<<len(ch)):
  B=np.zeros((n,n))
  for a,b,c in E:B[a,b]=1
  for i,j in enumerate(ch):
   a,b,c=E[j];B[a,b]=(-1)**((bit>>i)&1)
  sv=np.linalg.svd(B,compute_uv=False)
  for signs in product((-1,1),repeat=n):z.extend([sum(a*b for a,b in zip(sv,signs))]*degen)
 assert len(z)==len(e) and max(abs(np.sort(z)-e))<1e-10
 print('2x2 open full spin spectrum',J,'dangling pairs residual physical degeneracy',degen,'max err',max(abs(np.sort(z)-e)))
