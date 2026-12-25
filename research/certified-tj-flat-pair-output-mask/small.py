
from itertools import product,permutations
from collections import defaultdict
def basis(n):return [(sum((a==1)<<i for i,a in enumerate(s)),sum((a==2)<<i for i,a in enumerate(s)))for s in product(range(3),repeat=n)]
def an(z,k,spin):
 if not z[spin]>>k&1:return None,0
 sign=(-1)**((z[spin]&((1<<k)-1)).bit_count()+(z[0].bit_count()if spin else 0))
 a=list(z);a[spin]^=1<<k
 return tuple(a),sign
def B(n,i,j):
 R=defaultdict(int)
 for a in basis(n):
  for s in (0,1):
   z,c=an(a,i,s)
   if c:
    w,d=an(z,j,1-s)
    if d:R[w,a]+=(-1)**s*c*d
 return {k:v for k,v in R.items()if v}
def adj(A):return {(j,i):v for (i,j),v in A.items()}
def mul(A,B):
 R=defaultdict(int);I=defaultdict(list)
 for (i,j),v in B.items():I[i].append((j,v))
 for (i,j),v in A.items():
  for k,w in I[j]:R[i,k]+=v*w
 return {k:v for k,v in R.items()if v}
def mult(A,c):return {k:v*c for k,v in A.items()if v*c}
def h(x,i):return not ((x[0]|x[1])>>i&1)
def diag(n,f,c=1):return {(x,x):c for x in basis(n)if f(x)}

from fractions import Fraction as F
from itertools import combinations
def add(A,B):
 R=defaultdict(int,A)
 for e,v in B.items():R[e]+=v
 return {e:v for e,v in R.items()if v}
def psd(A,bs):
 C=[[F(A.get((a,b),0))for b in bs]for a in bs]
 assert all(C[i][j]==C[j][i]for i in range(len(C))for j in range(len(C)))
 for i in range(len(C)):
  q=C[i][i];assert q>=0
  if q==0:assert all(C[i][j]==0 for j in range(i+1,len(C)));continue
  for j in range(i+1,len(C)):
   for k in range(j,len(C)):C[j][k]-=C[i][j]*C[i][k]/q;C[k][j]=C[j][k]
hfun=h
for n,h in [(4,2),(6,2),(6,4)]:
 E=[(i,(i+1)%n)for i in range(n)];M=len(E);bs=[x for x in basis(n)if x[0].bit_count()==x[1].bit_count()==(n-h)//2]
 bsset=set(bs)
 S={}
 for i,j in E:
  b=B(n,i,j);S=add(S,mul(adj(b),b))
 # exact real flat vectors; k=2 orthogonal pair, k=4 only on cycle4 Hadamard.
 signs=[(1,)*M,tuple((-1)**j for j in range(M))]
 groups=[[s]for s in product((-1,1),repeat=M)]+[signs]
 if M==4:groups.append([tuple((-1)**((a&j).bit_count())for j in range(4))for a in range(4)])
 for ss in groups:
  k=len(ss);assert all(sum(a*b for a,b in zip(x,y))==M*(i==j)for i,x in enumerate(ss)for j,y in enumerate(ss))
  G={};R={}
  for s in ss:
   C={}
   for z,(i,j) in zip(s,E):C=add(C,mult(B(n,i,j),z))
   G=add(G,mul(adj(C),C));R=add(R,mul(C,adj(C)))
  # G numerator 2M times signal; creation R same; diagonal local mask upper
  A={};O={};C={}
  for x in bs:
   H={i for i in range(n)if hfun(x,i)}
   nh=sum(i in H and j in H for i,j in E)
   direct=off=0
   for i in range(n):
    if i in H:continue
    b=sum(j in H for j in ((i-1)%n,(i+1)%n));d=2-b
    if d:direct+=(nh+1+2*b)*(d+1);off+=(nh+2*b)*(d+1)
   A[x,x]=F(k*direct,2);O[x,x]=F(k*off,2)
   if k==1:C[x,x]=2*sum(sum(not ({u,v}&(H-{i,j}))for u,v in E)for i,j in E if i in H and j in H)
  psd(add(A,mult(G,-1)),bs);psd(add(add(O,mult(G,-1)),mult(S,k)),bs)
  if k==1:psd(add(C,mult(R,-1)),bs)
 print('ring',n,'holes',h,'all',len(groups),'flat channel tests PASS')
