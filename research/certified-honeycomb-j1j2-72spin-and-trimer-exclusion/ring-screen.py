import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh,LinearOperator
from itertools import product,combinations
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
p=Path('qmbl_honeycomb_tdl');R0=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)];C=[(0,0),(1,1),(2,-1)]
P=sorted((x+i,y+j,s)for x,y,s in R0 for i,j in C);N=18;IX={a:i for i,a in enumerate(P)}
def dist(a,b):
 x,y,s=a;i,j,t=b;u=3*(i-x)+t-s;v=3*(j-y)+t-s
 return u*u+v*v+u*v
def center(x,y):return x+2*y,x-y
def points(x,y):u,v=center(x,y);return [(a+u,b+v,s)for a,b,s in R0]
m=np.array([s.bit_count()-3 for s in range(64)])
Z=[];R=[]
for i in range(6):
 Z.append(np.diag(2*((np.arange(64)>>i)&1)-1))
 A=np.zeros((64,64));ss=np.flatnonzero(~(np.arange(64)>>i)&1);A[ss^(1<<i),ss]=1;R.append(A)
def weight(d,J):return 1 if d==3 else J if d==9 else 0
def basis(J,K):
 qraw=np.load(p/f'upper_{J.numerator}_{J.denominator}.npy');idx=np.array([sum(1<<i for i in c)for c in combinations(range(N),9)],np.int64);q=np.zeros(2**N);q[idx]=qraw;q/=np.linalg.norm(q);q=q.reshape([2]*N,order='F')
 rho=np.zeros((64,64))
 for x,y in C:
  ids=[IX[a+x,b+y,s]for a,b,s in R0];rem=[i for i in range(N)if i not in ids]
  A=q.transpose(ids+rem).reshape(64,-1,order='F');D=A@A.T
  # six cyclic rotations in actual ring vertex ordering
  D=D.reshape([2]*12,order='F')
  for k in range(6):
   u=list(range(k,6))+list(range(k));rho+=D.transpose(u+[a+6 for a in u]).reshape(64,64,order='F')/18
 rho=(rho+rho[::-1,::-1])/2
 B=[];weights=[];Ms=[]
 for s in range(4):
  ix=np.flatnonzero(m==s);A=rho[np.ix_(ix,ix)]
  if s==0:
   for sign in(-1,1):
    E=[]
    for a in range(len(ix)//2):
     v=np.zeros(len(ix));v[a]=1;v[-1-a]=sign;E.append(v/np.sqrt(2))
    U=np.column_stack(E);e,v=eigh(U.T@A@U)
    for k in np.argsort(e)[::-1]:
     a=np.zeros(64);a[ix]=U@v[:,k];B.append(a);weights.append(e[k]);Ms.append(0)
  else:
   e,v=eigh(A)
   for k in np.argsort(e)[::-1]:
    a=np.zeros(64);a[ix]=v[:,k];B.extend([a,a[::-1]]);weights.extend([e[k]]*2);Ms.extend([s,-s])
 B=np.column_stack(B);weights=np.array(weights);Ms=np.array(Ms);sel=[]
 for a in np.argsort(weights)[::-1]:
  if a in sel:continue
  pair=[a]if Ms[a]==0 else[a,np.argmax(abs(B.T@B[::-1,a]))]
  if len(sel)+len(pair)>K:continue
  sel+=list(map(int,pair))
  if len(sel)>=K:break
 return B[:,sel],Ms[sel]
def solve(J,K,shape):
 V,M=basis(J,K);K=len(M);assert np.max(abs(V.T@V-np.eye(K)))<1e-8
 H=np.zeros((64,64));ring=points(0,0)
 for i,j in combinations(range(6),2):
  w=weight(dist(ring[i],ring[j]),J)
  if w:H+=float(w)*(Z[i]@Z[j]+2*R[i]@R[j].T+2*R[i].T@R[j])
 H=V.T@H@V;Zm=[V.T@a@V for a in Z];Pm=[V.T@a@V for a in R]
 coords=shape;E=[]
 for i,a in enumerate(coords):
  for j,b in enumerate(coords[i+1:],i+1):
   for u,x in enumerate(points(*a)):
    for v,y in enumerate(points(*b)):
     w=weight(dist(x,y),J)
     if w:E.append((i,j,u,v,float(w)))
 n=len(coords)
 pair=defaultdict(lambda:np.zeros((K*K,K*K)))
 for i,j,u,v,w in E:pair[i,j]+=w*(np.kron(Zm[u],Zm[v])+2*np.kron(Pm[u],Pm[v].T)+2*np.kron(Pm[u].T,Pm[v]))
 msum=np.zeros((K,)*n,dtype=int)
 for i in range(n):sh=[1]*n;sh[i]=K;msum+=M.reshape(sh)
 mask=msum==0;groups={s:np.flatnonzero((M[:,None]+M[None,:]).ravel()==s)for s in range(-6,7)}
 tab=[]
 for (i,j),h in pair.items():
  ax=[i,j]+[k for k in range(n)if k not in(i,j)];inv=np.argsort(ax);hs=[(g,h[np.ix_(g,g)])for g in groups.values()if len(g)];tab.append((ax,inv,hs))
 def mv(x):
  v=np.zeros((K,)*n);v[mask]=x;y=np.zeros_like(v)
  for i in range(n):w=np.moveaxis(v,i,0);y+=np.moveaxis((H@w.reshape(K,-1)).reshape((K,)*n),0,i)
  for ax,inv,hs in tab:
   w=v.transpose(ax).reshape(K*K,-1);z=np.zeros_like(w)
   for g,h in hs:z[g]=h@w[g]
   y+=z.reshape((K,)*n).transpose(inv)
  return y[mask]
 dim=int(mask.sum());e,w=eigsh(LinearOperator((dim,dim),matvec=mv,dtype=float),k=1,which='SA',tol=1e-9,v0=np.random.default_rng(826).normal(size=dim))
 print('HC RING',J,K,shape,'seams',len(E),'dim',dim,float(e[0]/(4*6*n)),flush=True)
for J in(F(1,4),F(3,10)):
 for K in(16,24,32):solve(J,K,list(product(range(2),range(2))))
