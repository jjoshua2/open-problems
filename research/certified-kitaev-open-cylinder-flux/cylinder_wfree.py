import numpy as np
from itertools import product
def geometry(L,M,kind):
 if kind=='hex':
  n=12;key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12)
 else:
  n=L*M;key=lambda x,y:(x%L,y%M)
 reps={key(x,y):(x,y)for x,y in product(range(n),repeat=2)}
 assert len(reps)==n
 X=sorted(reps);ix={s:i for i,s in enumerate(X)}
 bonds=[]
 for i,k in enumerate(X):
  x,y=reps[k]
  for col,(dx,dy) in enumerate(((1,0),(0,1),(0,0))):
   j=ix[key(x-dx,y-dy)]
   bonds.append((i,j,col))
 assert len(set((i,j)for i,j,c in bonds))==3*n
 # tree gauge fix spanning connected 2n graph
 parent=list(range(2*n))
 def root(i):
  while i!=parent[i]:i=parent[i]
  return i
 tree=[];extra=[]
 for i,j,c in bonds:
  a,b=root(i),root(n+j)
  if a!=b:parent[a]=b;tree.append((i,j,c))
  else:extra.append((i,j,c))
 assert len(tree)==2*n-1 and len(extra)==n+1
 # plaquette cycle: A(x,y)->B(x-1,y)->A(x-1,y+1)->B(x-1,y+1)->A(x,y+1)->B(x,y)-> A(x,y)
 pla=[]
 # use 6-step distinct cycles from graph; short winding loops in 3x4 need explicit hex coordinates.
 for k in X:
  x,y=reps[k]
  a=[ix[key(x,y)],ix[key(x-1,y+1)],ix[key(x,y+1)]]
  b=[ix[key(x-1,y)],ix[key(x-1,y+1)],ix[key(x,y)]]
  edges=[(a[t],b[t])for t in range(3)]+[(a[(t+1)%3],b[t])for t in range(3)]
  # actual chosen displacement: A(x-1,y+1) -> B(x-1,y) yes.
  assert len(set(a))==len(set(b))==3 and all((i,j)in set((u,v)for u,v,c in bonds)for i,j in edges)
  pla.append(edges)
 # local D ordering, gauge pair orientation A then B, c final pairs A_i B_i.
 order=[4*i+c for i,j,c in bonds for _ in (0,)] # build actual permutation separately
 order=[k for i,j,c in bonds for k in (4*i+c,4*(n+j)+c)]+[k for i in range(n) for k in (4*i+3,4*(n+i)+3)]
 assert sorted(order)==list(range(8*n))
 sign=(-1)**sum(a>b for t,a in enumerate(order)for b in order[t+1:])
 return n,bonds,tree,extra,pla,sign
from fractions import Fraction as F
from math import isqrt
D=1<<18
def ceilingsqrt(x):
 # floats only propose integer sqrt; certify by repair all entries
 assert int(x.max(initial=0))<2**62
 y=np.ceil(np.sqrt(x.astype(float))).astype(np.int64)
 while np.any(((y-1)*(y-1)>=x)&(y>0)):y-=((y-1)*(y-1)>=x)&(y>0)
 while np.any(y*y<x):y+=(y*y<x)
 assert np.all(y*y>=x)
 assert np.all((y==0)|((y-1)*(y-1)<x))
 return y
def det_bareiss(B):
 A=[[int(x)for x in row]for row in B];n=len(A);prev=1;sg=1
 for k in range(n-1):
  if A[k][k]==0:
   p=next((j for j in range(k+1,n)if A[j][k]),None)
   if p is None:return 0
   A[k],A[p]=A[p],A[k];sg=-sg
  q=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    a=A[i][j]*q-A[i][k]*A[k][j]
    assert a%prev==0
    A[i][j]=a//prev
  for i in range(k+1,n):A[i][k]=0
  prev=q
 return sg*A[-1][-1]
def certified_batch(B):
 n=B.shape[1]
 assert n<=16 and np.max(np.abs(B))<=1
 U,s,V=np.linalg.svd(B.astype(float)); qr=np.rint(U*D).astype(np.int64); sr=np.maximum(0,np.rint(s*D)).astype(np.int64); vr=np.rint(V*D).astype(np.int64)
 # Uniform integer multiplication overflow guard before exact products.
 assert np.max(np.abs(qr))<=D and np.max(np.abs(vr))<=D and np.max(sr)<=3*D
 assert n*3*D**3+D**3<2**63
 # Rank-one reconstruction, exact residual rounded UP entrywise.
 R=B*D**3-(qr*sr[:,None,:])@vr
 r=(np.abs(R)+D**2-1)//D**2
 assert int(r.max())**2*n**3 < 2**63
 residual=ceilingsqrt(n*np.sum(r*r,axis=(1,2)))
 # upper triangle rank-one nuclear sum, use norms outward.
 u2=np.sum(qr*qr,axis=1);v2=np.sum(vr*vr,axis=2)
 un=ceilingsqrt(u2);vn=ceilingsqrt(v2)
 assert int(sr.max())*int(un.max())*int(vn.max())*n<2**63
 assert int(sr.max())*int(un.max())*int(vn.max())*n+int(residual.max())*D**2+D**2<2**63
 numerator=np.sum(sr*un*vn,axis=1)+residual*D**2
 upper=(numerator+D**2-1)//D**2 # units 1/D
 # Dual contraction estimate and lower min singular value on demand.
 Gu=qr.transpose(0,2,1)@qr-D**2*np.eye(n,dtype=np.int64)
 Gv=vr@vr.transpose(0,2,1)-D**2*np.eye(n,dtype=np.int64)
 du=np.max(np.sum(np.abs(Gu),axis=2),axis=1);dv=np.max(np.sum(np.abs(Gv),axis=2),axis=1)
 assert np.all(du+dv<D**2)
 # ||U V^T||<=1+(du+dv)/D²; dual value numerator Tr B^T U V.
 dual=np.sum(B*(qr@vr),axis=(1,2))
 # exact rational LB nuclear norm = dual/(D²+du+dv)
 return upper,dual,du,dv,sr[:,-1],residual
def high_precision(B):
 Q=1<<38; a,b=B.shape;n=min(a,b)
 u,s,v=np.linalg.svd(B.astype(float),full_matrices=False)
 def convert(A):return np.vectorize(int,otypes=[object])(np.rint(A*Q).astype(object))
 U=convert(u);S=convert(s);V=convert(v);assert all(x>=0 for x in S)
 R=B.astype(object)*Q**3-(U*S[None,:])@V
 rup=(np.abs(R)+Q**2-1)//Q**2
 def cs(x):j=isqrt(int(x));return j+(j*j<int(x))
 rho=cs(n*sum(int(x)**2 for x in rup.ravel()))
 un=[cs(sum(int(x)**2 for x in U[:,j]))for j in range(n)]
 vn=[cs(sum(int(x)**2 for x in V[j,:]))for j in range(n)]
 trhi=F(sum(int(s)*a*b for s,a,b in zip(S,un,vn)),Q**3)+F(rho,Q)
 Gu=U.T@U-Q**2*np.eye(n,dtype=object);Gv=V@V.T-Q**2*np.eye(n,dtype=object)
 du=max(sum(abs(int(x))for x in row)for row in Gu);dv=max(sum(abs(int(x))for x in row)for row in Gv)
 assert du+dv<Q**2
 dual=sum(int(x)for x in (B*(U@V)).ravel())
 trlo=F(dual,Q**2+du+dv)
 sml=max(F(0),F(int(S[-1]),Q)*(1-F(du+dv,Q**2))-F(rho,Q))
 smu=F(int(S[-1]),Q)*(1+F(du+dv,Q**2))+F(rho,Q)
 return trlo,trhi,sml,smu
def cyl_classes():
 L=M=6;n=L*M;X=list(product(range(L),range(M)));ix={x:i for i,x in enumerate(X)}
 E=[]
 for i,(x,y) in enumerate(X):
  for c,(dx,dy) in enumerate(((0,0),(-1,0),(0,-1))):
   a,b=x+dx,(y+dy)%M
   if(a,b)in ix:E.append((i,ix[a,b],c))
 # all-positive representative with W_y=+, and one cut sign on every wrap y-bond gives W_y=-.
 for seam in (1,-1):
  B=np.zeros((n,n),dtype=np.int64)
  for i,j,c in E:
   B[i,j]=seam if c==2 and X[i][1]==0 else 1
  # all local face flux products + (twisted seam cuts each face even).
  npla=0
  for x,y in X:
   if x==0:continue
   a=[ix[(x,y)],ix[(x-1,(y+1)%M)],ix[(x,(y+1)%M)]]
   b=[ix[(x-1,y)],ix[(x-1,(y+1)%M)],ix[(x,y)]]
   W=np.prod([B[a[t],b[t]]*B[a[(t+1)%3],b[t]]for t in range(3)])
   assert W==1;npla+=1
  assert npla==30
  for x in range(L):
   W=np.prod([B[ix[x,y],ix[x,y]]*B[ix[x,(y+1)%M],ix[x,y]]for y in range(M)])
   assert W==seam
  lo,hi,_,_=high_precision(B)
  print("conditional vortex-free cylinder oriented winding",seam,"raw E interval",str(-hi),str(-lo),float(-hi),float(-lo),flush=True)
cyl_classes()
