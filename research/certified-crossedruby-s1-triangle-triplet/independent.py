import json,math,numpy as np
from fractions import Fraction as F
from itertools import product,combinations
from scipy.sparse import coo_matrix,eye,csr_matrix
from collections import Counter
S=json.load(open('triangle-results.json'))
# Alternate integer matrix build via Tminus Tplus + Tz(Tz+1); reverse basis order.
def rowsum(A):return max(sum(abs(int(v)) for v in row) for row in A.toarray())
def safe(A,B):
 assert rowsum(A)*rowsum(B)<2**62
 return A@B
for rec in S:
 js=(1,1,1)+tuple(rec['abc']);m0=[m for m in product(*(range(-j,j+1) for j in js)) if sum(m)==0][::-1]
 m1=[m for m in product(*(range(-j,j+1) for j in js)) if sum(m)==1][::-1]
 n=len(m0);idx={m:i for i,m in enumerate(m0)};idx1={m:i for i,m in enumerate(m1)}
 G=np.array([math.prod(math.comb(2*j,m+j) for j,m in zip(js,v)) for v in m0],dtype=np.int64)
 def cas(inds):
  ri=[];ci=[];vv=[]
  for col,v in enumerate(m0):
   for p in inds:
    if v[p]<js[p]:
     w=list(v);w[p]+=1;ri.append(idx1[tuple(w)]);ci.append(col);vv.append(v[p]+js[p]+1)
  plus=coo_matrix((np.array(vv,dtype=np.int64),(ri,ci)),shape=(len(m1),n)).tocsr()
  ri=[];ci=[];vv=[]
  for col,v in enumerate(m1):
   for p in inds:
    if v[p]>-js[p]:
     w=list(v);w[p]-=1;ri.append(idx[tuple(w)]);ci.append(col);vv.append(js[p]-v[p]+1)
  minus=coo_matrix((np.array(vv,dtype=np.int64),(ri,ci)),shape=(n,len(m1))).tocsr()
  Z=np.array([sum(v[p] for p in inds) for v in m0],dtype=np.int64)
  C=safe(minus,plus)+csr_matrix((Z*(Z+1),(range(n),range(n))),shape=(n,n))
  assert np.array_equal(G[:,None]*C.toarray(),(G[:,None]*C.toarray()).T)
  return C
 I=eye(n,dtype=np.int64,format='csr');A=-2880*I
 for i in range(3):
  C=cas((i,(i+1)%3,i+3))
  # Expanded polynomial rather than sequential source factor product.
  C2=safe(C,C);C3=safe(C2,C);C4=safe(C3,C)
  assert rowsum(C4)+38*rowsum(C3)+432*rowsum(C2)+1440*rowsum(C)<2**61
  # (C-6)(C-12)(C-20)=C³-38C²+432C−1440
  P=-C4+38*C3-432*C2+1440*C
  assert safe(P,P-1440*I).nnz==0
  A=A+P+360*C
 Q=A.toarray();assert int(max(abs(Q).ravel()))*int(max(G))<2**60
 Q=G[:,None]*Q;assert np.array_equal(Q,Q.T) and n==rec['n']
 if rec['kernel'] is not None:
  v=np.array(rec['kernel'][::-1],dtype=np.int64);assert all(sum(int(Q[i,j])*int(v[j]) for j in range(n))==0 for i in range(n))
  Q=Q+1440*np.outer(v,v)
 # alternate ordering and scale, independent untrusted Cholesky proposal; exact remainder.
 shift=rec['shift'];scale=8192
 L=np.rint(np.linalg.cholesky(Q.astype(float)-shift*np.eye(n))*scale).astype(np.int64)
 M=max(sum(int(v)**2 for v in row) for row in L)
 assert M+int(max(abs(Q).ravel()))*scale**2<2**62
 R=Q*scale**2-L@L.T
 margin=min(int(R[i,i])-sum(abs(int(R[i,j]))for j in range(n)if j!=i)for i in range(n))
 assert margin>0
 print(rec['abc'],n,'independent Tminus Tplus reversed PSD margin',margin)
# Actual geometry constructed from center links and faces, not vertex-clique search.
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
for X,Y in [(4,4),(6,8),(10,6),(16,12),(24,18),(16,18)]:
 centers=list(product(range(X),range(Y)));N=6*len(centers)
 def v(p,j):return ((p[0]+D[j][0])%X,(p[1]+D[j][1])%Y)
 T={}
 for p in centers:
  for j in range(3):
   q=v(p,j);site=frozenset([(p,j),(p,(j+1)%6),(q,(j+3)%6),(q,(j+4)%6)])
   T[frozenset((p,q))]=site
 assert len(T)==N//2
 b=Counter(frozenset(pair) for t in T.values() for pair in combinations(t,2));assert len(b)==3*N and set(b.values())=={1}
 assert set(Counter(x for t in T.values() for x in t).values())=={2}
 faces=[frozenset((p,v(p,0),v(p,j))) for p in centers for j in [1,5]]
 assert len(faces)==len(set(faces))==N//3
 cov=Counter()
 for face in faces:
  keys=[frozenset(e) for e in combinations(face,2)];tt=[T[k] for k in keys];cov.update(keys)
  core=[next(iter(a&b)) for a,b in combinations(tt,2) if len(a&b)==1];assert len(core)==len(set(core))==3 and len(set.union(*(set(t) for t in tt)))==9
 assert set(cov)==set(T) and set(cov.values())=={2}
 if X%8==0 and Y%6==0 and X>=16 and Y>=12:
  O=[(0,0),(0,-1),(1,-1),(1,-1),(1,0),(0,0)]
  def own(x):
   p,k=x;return ((p[0]-O[k][0])%X//8,(p[1]-O[k][1])%Y//6)
  counts=Counter(own((p,k)) for p in centers for k in range(6));inter=Counter();cross=Counter()
  for e in b:
   a,c=map(own,e)
   if a==c:inter[a]+=1
   else:cross.update((a,c))
  assert set(counts.values())=={288} and set(inter.values())=={808} and set(cross.values())=={112}
 print(X,Y,'independent center-link and face exact cover PASS')
# Exact thermal independent Taylor/atanh with rational outward truncation.
T=json.load(open('thermal-results.json'));U=F(T['U']);mu0=4*(U+2);assert F(T['ground_triplet'])==-F(4,3)-U
def exup(x):return 1/sum(x**k/F(math.factorial(k)) for k in range(121))
def lnup(x):
 k=0
 while x>2:x/=2;k+=1
 def f(x):
  z=(x-1)/(x+1);return sum(2*z**(2*i+1)/F(2*i+1) for i in range(100))+2*z**201/(201*(1-z*z))
 return f(x)+k*f(F(2))
for q in T['rows']:
 t,b=map(F,[q['T'],q['b']])
 Z=sum(d*exup(b*s*(s+1)) for s,d in enumerate([3,18,30,21,9]));Z=F(-((-Z.numerator*10**25)//Z.denominator),10**25)
 mu=(mu0+t*lnup(Z))/(1-t*b);assert mu<=F(q['mu_upper'])
 p=max(F(0),F(2,3)-mu/4);assert F(q['triplet_lower'])<=p
 print(float(t),'thermal p1',float(F(q['triplet_lower'])))
