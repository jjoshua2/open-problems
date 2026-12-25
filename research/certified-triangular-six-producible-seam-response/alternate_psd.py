import os,json
from itertools import combinations,permutations,product
from collections import defaultdict
from fractions import Fraction as F
import numpy as np
from scipy.sparse import csr_matrix,eye,kron
from flint import fmpz_mat
os.chdir('qmbl_triangular_seam_response/class6')
# independent rooted graph enumeration, canonical via every permutation with sorted degree.
steps=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
def norm(S):
 x,y=min(S);return frozenset((a-x,b-y)for a,b in S)
sets={frozenset([(0,0)])}
def canon(S):
 s=list(S);N=len(s);E=list(combinations(range(N),2))
 A=[[int((q[0]-p[0],q[1]-p[1])in steps)for q in s]for p in s]
 deg=list(map(sum,A))
 return min(tuple(A[p[i]][p[j]]for i,j in E)for p in permutations(range(N))if [deg[i]for i in p]==sorted(deg))
def basis(N,r,par):
 # construct copy sym orbit by multiset blocks, independent complement parity.
 M=N*r;d=1<<M;mask=(1<<N)-1
 def key(x):return tuple(sorted((x>>(j*N))&mask for j in range(r)))
 def flip(k):return tuple(sorted(mask^x for x in k))
 groups=defaultdict(list)
 for x in range(d):
  if x.bit_count()==M//2:groups[key(x)].append(x)
 rows=[];cols=[];coef=[];kcol=0
 for k in sorted(groups):
  f=flip(k)
  if f<k:continue
  if f==k and par<0:continue
  for x in groups[k]:rows.append(x);cols.append(kcol);coef.append(1)
  if f!=k:
   for x in groups[f]:rows.append(x);cols.append(kcol);coef.append(par)
  kcol+=1
 T=csr_matrix((np.array(coef,np.int64),(rows,cols)),shape=(d,kcol))
 return T
def local(N):
 d=1<<N;x=np.arange(d,dtype=np.int64);I=eye(d,dtype=np.int64,format='csr')
 pa=[]
 for i in range(N):
  dst=x^(1<<i);z=2*((x>>i)&1)-1
  pa.append([csr_matrix((np.ones(d,np.int64),(dst,x)),shape=(d,d)),csr_matrix((z,(dst,x)),shape=(d,d)),csr_matrix((z,(x,x)),shape=(d,d))])
 # Pauli Y=i times real skew with Z sign as above
 def swap(i,j):
  dst=x^((((x>>i)^(x>>j))&1)*((1<<i)|(1<<j)))
  return csr_matrix((np.ones(d,np.int64),(dst,x)),shape=(d,d))
 E=list(combinations(range(N),2));H={e:2*swap(*e)-I for e in E}
 def curr(i,j,a):
  P=swap(i,j);s=pa[i][a];C=P@s-s@P
  # 4O=i[P,sigma]; if a=Y, sigma=i*real so real=-comm.
  return (-C,0)if a==1 else(C,1)
 return I,pa,H,curr
def build(N,r,p,co):
 I,pa,H,curr=local(N);E=list(combinations(range(N),2));d=1<<(N*r)
 def emp(m):
  a=csr_matrix([[1]],dtype=np.int64)
  for j in reversed(range(r)):a=kron(a,m.get(j,I),format='csr')
  return a
 Q=csr_matrix((d,d),dtype=np.int64)
 den=16000 if r==2 else 48000
 for a in range(r):
  for e,w in zip(E,p):
   if w:Q+=den//(4*r)*emp({a:H[e]})
 for a,b in combinations(range(r),2):
  def dot(i,j):
   return sum(((-1 if u==1 else 1)*emp({a:pa[i][u],b:pa[j][u]})for u in range(3)),csr_matrix((d,d),dtype=np.int64))
  for i in range(N):Q-=den*3//(8*(r*(r-1)//2))*dot(i,i)
  for (i,j),w in zip(E,p):
   if w:Q-=den//(8*(r*(r-1)//2))*(dot(i,j)+dot(j,i))
  O=[]
  for i,j in E:O.append([curr(i,j,u)for u in range(3)])
  for i in range(N):
   oo=[]
   for u in range(3):
    v=[curr(i,j,u)for j in range(N)if i!=j and p[E.index(tuple(sorted((i,j))))]]
    assert v
    oo.append((sum((z for z,_ in v),csr_matrix(I.shape,dtype=np.int64)),v[0][1]))
   O.append(oo)
  for c,oo in zip(co,O):
   for R,ph in oo:Q-=c*(-1 if ph else 1)*emp({a:R,b:R})
 return Q,den
def cert(Q,den,N,r,alpha,par):
 T=basis(N,r,par);A=(T.T@Q@T-int(den*N*alpha)*(T.T@T)).toarray()
 assert np.array_equal(A,A.T)
 L=np.linalg.cholesky(A.astype(float)-.125*np.eye(len(A)));scale=2**20
 X=np.rint(L*scale).astype(np.int64)
 assert max(abs(int(z))for z in X.flat)<2**62
 def fl(A):return fmpz_mat(A.shape[0],A.shape[1],list(map(int,A.flat)))
 Z=fl(A)*scale**2-fl(X)*fl(X).transpose()
 minrow=min(int(Z[i,i])-sum(abs(int(Z[i,j]))for j in range(len(A))if i!=j)for i in range(len(A)))
 assert minrow>0
 return len(A),minrow
count=0
for N in range(2,7):
 sets={norm(set(s)|{(x+dx,y+dy)})for s in sets for x,y in s for dx,dy in steps if (x+dx,y+dy)not in s}
 if N<6:continue
 pats={canon(s)for s in sets};stored={tuple(v['p']):v['coeff']for v in json.load(open(f'prod{N}.json'))}
 assert pats==set(stored)
 for z in json.load(open('prod6_polish.json')):
  original=next(r for r in json.load(open('prod6.json'))if r['p']==z['p'])
  if z['value']>original['value']:stored[tuple(z['p'])]=z['coeff']
 print('literal rooted enumeration',N,len(sets),len(pats),flush=True)
 for p,co in stored.items():
  if N==4 and p==(0,1,1,1,1,1):
   r=3;co=json.load(open('threecopy_coeff.json'))
  else:r=2
  Q,den=build(N,r,p,co)
  assert (Q-Q.T).nnz==0
  for alpha in ([F(-91,200),F(-481,1000)]if N<=3 else [F(-3981,8000)]):
   for par in (1,-1):print('alternate',N,r,p,alpha,par,cert(Q,den,N,r,alpha,par),flush=True);count+=1
assert count==44
print('ALL 44 alternate exact sparse commutator and arbitrary integer Gram PSD PASS')
