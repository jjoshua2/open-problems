from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
from math import floor,ceil
import numpy as np
from scipy.sparse import coo_matrix,diags,kron,csr_matrix
from scipy.linalg import cholesky,eigh
# Independent AHU tree canonicalization; no degree-group edge permutations.
def tree_key(adj):
 def sig(v,p):return '('+''.join(sorted(sig(w,v)for w in adj[v]if w!=p))+')'
 return min(sig(v,None)for v in range(len(adj)))
trees={'(())':[{1},{0}]};shapes=[]
abstract={}
for n in range(1,8):
 if n>1:
  d={}
  for G in trees.values():
   for i,L in enumerate(G):
    if len(L)==4:continue
    A=[set(x)for x in G]+[{i}];A[i].add(n)
    d[tree_key(A)]=A
  trees=d
 # independent edge incidence indexing from vertex adjacency
 current=[]
 for G in trees.values():
  E=list((i,j)for i in range(n+1)for j in sorted(G[i])if i<j)
  current.append(('tree',[[k for k,e in enumerate(E)if i in e]for i in range(n+1)]))
 if n==6:current.append(('hex',[[i,(i+1)%6]for i in range(6)]))
 if n==7:current.append(('hextail',[[0,1,6]]+[[i,(i+1)%6]for i in range(1,6)]+[[6]]))
 assert len(current)==[1,1,2,3,5,10,19][n-1]
 abstract[n]=set(trees)
 shapes.extend(current)
 print('AHU independent abstract count',n,len(current))
D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def ends(e):a,i=e;return (0,a),(1,add(a,D[i]))
def inc(v):s,a=v;return {(a,i)if s==0 else(sub(a,D[i]),i)for i in range(4)}
assert len({sub(a,b)for a in D for b in D if a!=b})==12
sets={frozenset((((0,0,0),0),))}
for n in range(1,8):
 count=set();cyc=0
 for S in sets:
  vs=sorted(set(v for e in S for v in ends(e)));ix={v:i for i,v in enumerate(vs)}
  A=[set()for _ in vs]
  for e in S:
   i,j=[ix[v]for v in ends(e)];A[i].add(j);A[j].add(i)
  if len(vs)==n+1:count.add(tree_key(A))
  else:
   assert n in (6,7) and len(vs)==n
   deg=sorted(map(len,A));assert deg==([2]*6 if n==6 else [1]+[2]*5+[3]);cyc+=1
 assert count==abstract[n] and len(sets)==[1,6,33,182,1020,5784,33103][n-1]
 print('literal infinite rooted census',n,len(sets),'cycles',cyc,flush=True)
 if n<7:sets={S|{e}for S in sets for f in S for v in ends(f)for e in inc(v)-S}
# Independent 4A via signed collective Sz and ladder Gram.
for label,T in shapes:
 n=max(sum(T,[]))+1;N2=2*n
 basis={q:[x for x in product((-1,1),repeat=N2)if sum(x)==q]for q in (-2,0,2)}
 B=basis[0];N=len(B);ix={x:i for i,x in enumerate(B)};idx={q:{v:j for j,v in enumerate(basis[q])}for q in (-2,2)}
 H=csr_matrix((N,N),dtype=np.int64)
 for t in T:
  J=t+[i+n for i in t];sign=[1]*len(t)+[-1]*len(t)
  zz=np.array([sum(a*x[i]for i,a in zip(J,sign))**2 for x in B],dtype=np.int64)
  assert np.all(zz%2==0)
  H=H+diags(zz//2,dtype=np.int64)
  for delta in (-2,2):
   r=[];c=[];v=[]
   for k,x in enumerate(B):
    for i,a in zip(J,sign):
     if x[i]+delta in (-1,1):
      y=list(x);y[i]+=delta;r.append(idx[delta][tuple(y)]);c.append(k);v.append(a)
   G=coo_matrix((v,(r,c)),shape=(len(basis[delta]),N),dtype=np.int64).tocsr()
   H=H+G.T@G
 assert (H-H.T).nnz==0
 scale=4
 if label=='hex':
  # independent current C from -[P,sigma_i] tensor [P,sigma_i], not nested doubled swap.
  N1=1<<n
  def bit(m,i):return (m>>(n-1-i))&1
  def swapmat(i,j):
   row=[m^(((1<<(n-1-i))|(1<<(n-1-j)))if bit(m,i)!=bit(m,j)else 0)for m in range(N1)]
   return coo_matrix((np.ones(N1,dtype=np.int64),(row,np.arange(N1))),shape=(N1,N1)).tocsr()
  def pauli(i,a):
   if a==2:return diags([2*bit(m,i)-1 for m in range(N1)],dtype=np.int64).tocsr()
   row=[m^(1<<(n-1-i))for m in range(N1)]
   v=np.ones(N1,dtype=np.complex128)if a==0 else np.array([1j*(2*bit(m,i)-1)for m in range(N1)])
   return coo_matrix((v,(row,np.arange(N1))),shape=(N1,N1)).tocsr()
  full=csr_matrix((N1*N1,N1*N1),dtype=np.complex128)
  for i,j in T:
   P=swapmat(i,j)
   for a in range(3):
    X=pauli(i,a);Y=P@X-X@P
    full-=kron(Y,Y,format='csr')
  mask=[sum((x+1)//2*(1<<(N2-1-j))for j,x in enumerate(v))for v in B]
  C=full[mask,:][:,mask].toarray();assert np.all(C.imag==0)and np.array_equal(C.real,np.rint(C.real))
  C=C.real.astype(np.int64);assert np.array_equal(C,C.T)
  nonwin=eigh(H.toarray().astype(float),subset_by_index=(0,0),eigvals_only=True)[0]/4
  assert -.75+nonwin/(2*n)<-.4886423
  H=5*H-csr_matrix(C);scale=20
  print('independent hex correction raw nonwin',nonwin,flush=True)
 L={1:F(-1,4),2:F(-103,250),3:F(-103,250),4:F(-109,250),5:F(-109,250),6:F(-473,1000),7:F(-473,1000)}[n]
 target=scale*2*n*(L+F(3,4))
 if n==7:
  R=[min(i,ix[x[n:]+x[:n]])for i,x in enumerate(B)]
  Z=sorted(set(R));ri={r:i for i,r in enumerate(Z)}
  M=coo_matrix((np.ones(N,dtype=np.int64),(np.arange(N),[ri[r]for r in R])),shape=(N,len(Z))).tocsr()
  dmetric=np.asarray(M.sum(axis=0)).ravel();assert np.all(dmetric==2) and len(Z)==1716
  A=(M.T@H@M).toarray()
 else:A=H.toarray();dmetric=np.ones(N,dtype=np.int64)
 assert np.array_equal(A,A.T)
 N=len(A)
 if n==1:
  I=np.eye(N,dtype=np.int64);assert np.all((A-4*I)@(A-12*I)==0);continue
 e=eigh(A.astype(float)/dmetric[0],subset_by_index=(0,0),eigvals_only=True)[0];assert e>float(target)
 Q=1<<21;SS=Q*Q;C=A.astype(float);C.flat[::N+1]-=(float(target)+min(.25,(e-float(target))/2))*dmetric
 X=np.rint(cholesky(C,lower=True)*Q);V=X.astype(np.int64);m=int(np.abs(V).max());assert N*m*m<2**63
 norm=int((V*V).sum(axis=1,dtype=np.int64).max());assert norm<2**53
 G=X@X.T;assert np.array_equal(G,np.rint(G));G=G.astype(np.int64)
 # every binary64 product/signed partial sum exact by integer row-norm Cauchy <2^53
 if N<=252 or label=='hex':
  assert np.array_equal(G,V@V.T) # direct exact integers for smaller and critical corrected hex
 else:
  for i,j in product((0,N//3,N//2,N-1),repeat=2):assert G[i,j]==sum(int(a)*int(b)for a,b in zip(V[i],V[j]))
 R=A*SS-G;R.flat[::N+1]-=np.array([ceil(target*SS*int(d))for d in dmetric],dtype=np.int64)
 assert N*int(np.abs(R).max())<2**63
 d=np.diag(R).copy();R.flat[::N+1]=0;margin=int((d-np.abs(R).sum(axis=1,dtype=np.int64)).min());assert margin>0
 print('independent collective Gram exact',label,n,N,cut if False else target/scale,F(margin,SS*scale),flush=True)
def expI(x):
 x=F(x)
 if x<0:
  l,u=expI(-x);return 1/u,1/l
 term=a=F(1)
 for j in range(1,101):term*=x/j;a+=term
 assert x<102
 return F(floor(a*10**24),10**24),F(ceil((a+term*x/101/(1-x/102))*10**24),10**24)
def lnI(x):
 x=F(x);k=0
 while x>2:x/=2;k+=1
 while x<1:x*=2;k-=1
 def unit(y):
  z=(y-1)/(y+1);r=2*sum(z**(2*j+1)/(2*j+1) for j in range(70))
  return r,r+2*z**141/(141*(1-z*z))
 a,b=unit(x);c,d=unit(F(2))
 return (a+k*c,b+k*d)if k>=0 else(a+k*d,b+k*c)

ln2lo,ln2hi=lnI(2);U=F(-4886423,10000000)
for n,L,b,k,t,x in [(3,F(-103,250),F(875,1000),F(108196,10**6),F(142,1000),F(1121,1000)),(5,F(-109,250),F(941,1000),F(126016,10**6),F(102,1000),F(124,100)),(7,F(-473,1000),F(1049,1000),F(158290,10**6),F(328,10000),F(1444,1000))]:
 for j in (F(1,2),F(1),F(3,2)):
  z=(2*j*expI(b*(j+1)/2)[1]+(2*j+2)*expI(-b*j/2)[1])/(2*j+1)
  assert lnI(z)[1]-ln2lo<k*j*(j+1)
 A=ln2hi+F(15,8)*k;c=(F(5,2)*b+4*k)/3;cap=A+c*L;assert cap>0 and t*c<1
 margin=L-U-t*cap;assert margin>0
 print('independent entropy margin depth',n+1,'T',t,F(floor(margin*10**12),10**12))
 def tet(y):
  lo=hi=F(0)
  for j,m in ((0,2),(1,3),(2,1)):
   l,u=expI(-y*F(j*(j+1)-3,2));lo+=(2*j+1)*m*l;hi+=(2*j+1)*m*u
  return lnI(lo)[0]/4,lnI(hi)[1]/4
 h=F(1,10000);a,b0=tet(x);l,u=tet(x-h);v,w=tet(x+h)
 low=(a-u)/h+L/2;high=(w-a)/h+L/2
 mn=a+x*L/2+min(F(0),-high*x,low*(2/t-x))
 assert mn>(L-U)/t and ln2lo>(L-U)/t
 print('independent entropy tetra nonwin',F(floor((mn-(L-U)/t)*10**9),10**9))
print('all independent exact half-pyrochlore checks PASS')
