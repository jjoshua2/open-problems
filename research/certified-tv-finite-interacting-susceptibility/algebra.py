import itertools
import numpy as np
from scipy.sparse import csr_matrix,diags,eye
def comm(a,b):return a@b-b@a
def eq(a,b):
 c=(a-b).tocsr();c.eliminate_zeros();assert c.nnz==0
def graph(a,b,mode):
 pts=list(itertools.product(range(a),range(b))); idx={p:i for i,p in enumerate(pts)}
 n=len(pts);A=np.zeros((n,n),np.int64)
 for i,(x,y) in enumerate(pts):
  for dx,dy in [(1,0),(-1,0)]+([(0,1),(0,-1)] if b>1 else []):
   A[i,idx[((x+dx)%a,(y+dy)%b)]]=1
 f=np.array([(-1)**(x+(y if mode=='Q' else 0)) for x,y in pts],np.int64)
 h=-A;delta=f[:,None]*h*f[None,:]-h;j=h*f[None,:]-f[:,None]*h
 B=delta//2
 z=int(A.sum(axis=1)[0]);zp=int((B**2).sum(axis=1)[0]);w4=int(np.diag(B@B@B@B)[0])
 assert (A.sum(axis=1)==z).all() and ((B**2).sum(axis=1)==zp).all() and (np.diag(B@B@B@B)==w4).all()
 assert np.array_equal(comm(np.diag(f),comm(h,np.diag(f))),2*delta)
 assert np.array_equal(-comm(j,comm(h,j)),2*delta@delta@delta)
 return A,h,f,j,z,zp,w4
for a,b,mode in [(32,1,'Q'),(8,8,'Q'),(8,8,'stripe'),(6,1,'Q'),(6,6,'Q'),(6,6,'stripe')]:
 A,h,f,j,z,zp,w4=graph(a,b,mode);N=len(f);assert (zp,w4)==(4,36) if b>1 and mode=='Q' else (zp,w4)==(2,6)
 print('geometry',a,b,mode,'z,zp,w4',z,zp,w4)
 if a*b>36:continue
 # exact CAR toy sectors; rank2 on 6×6, rank3 on ring
 k=3 if b==1 else 2
 states=[sum(1<<i for i in s) for s in itertools.combinations(range(N),k)]; ix={s:i for i,s in enumerate(states)}
 def lift(M):
  a=[];b=[];v=[]
  for q,s in enumerate(states):
   for j in range(N):
    if not (s>>j&1):continue
    x=s^(1<<j);c=(-1)**((s&((1<<j)-1)).bit_count())
    for i in np.flatnonzero(M[:,j]):
     i=int(i)
     if x>>i&1:continue
     a.append(ix[x|(1<<i)]);b.append(q);v.append(int(M[i,j])*c*(-1)**((x&((1<<i)-1)).bit_count()))
  return csr_matrix((v,(a,b)),shape=(len(states),)*2,dtype=np.int64)
 H=lift(h);L=lift(j);O=lift(np.diag(f));J=L
 eq(comm(O,comm(H,O)),lift(2*(f[:,None]*h*f[None,:]-h)))
 eq(-comm(J,comm(H,J)),lift(2*np.linalg.matrix_power(f[:,None]*h*f[None,:]-h,3)))
 # centered densities a_i=2n_i-1 (twice D_i). Identity tested with overall factor 4.
 D=[diags([2*(s>>i&1)-1 for s in states],dtype=np.int64,format='csr') for i in range(N)]
 edges=list(zip(*np.where(np.triu(A,1)!=0)))
 V=sum((D[i]@D[j] for i,j in edges),csr_matrix(H.shape,dtype=np.int64))
 C=[comm(J,d) for d in D]
 M=[-comm(J,comm(d,J)) for d in D]
 rhs=sum((M[i]@D[j]+D[i]@M[j]+2*C[i]@C[j] for i,j in edges),csr_matrix(H.shape,dtype=np.int64))
 # actual imaginary J=iL, [J,[D_i D_j,J]]=-[L,[D_iD_j,L]], cross sign +2[L,D_i][L,D_j].
 eq(-comm(J,comm(V,J)),rhs)
 print('literal CAR full integer identities PASS',len(states),len(edges))
