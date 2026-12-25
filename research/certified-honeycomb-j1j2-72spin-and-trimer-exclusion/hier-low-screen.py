import json,numpy as np
from pathlib import Path
from itertools import product,combinations
from functools import lru_cache
from scipy.linalg import eigh
from fractions import Fraction as F
p=Path('qmbl_shastry_tdl')

p=Path('qmbl_honeycomb_tdl');N=18
R0=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)];C=[(0,0),(1,1),(2,-1)]
P=sorted((x+i,y+j,s)for x,y,s in R0 for i,j in C);IX={p:i for i,p in enumerate(P)}
def dist(a,b):
 x,y,s=a;i,j,t=b;u=3*(i-x)+t-s;v=3*(j-y)+t-s
 return u*u+v*v+u*v
def couple(a,b):
 z=dist(a,b)
 return DEN if z==3 else NUM if z==9 else 0
pw=2**np.arange(N,dtype=np.int64);words=np.arange(2**N,dtype=np.int64);m=(words[:,None]//pw[None,:])%2
@lru_cache(None)
def basis(s):return words[m.sum(axis=1)==s+9]
@lru_cache(None)
def mappings(s,i,delta):
 x=basis(s);v=m[x,i]
 if delta==0:return s,np.arange(len(x)),np.arange(len(x)),2*v-1
 ii=np.flatnonzero((v+delta>=0)&(v+delta<=1));tt=s+delta;y=basis(tt);dest=np.searchsorted(y,x[ii]+delta*pw[i]);assert np.array_equal(y[dest],x[ii]+delta*pw[i]);return tt,ii,dest,np.ones(len(ii),np.int64)
def change(s,x,i,delta):
 t,ii,jj,z=mappings(s,i,delta);y=np.zeros((len(basis(t)),x.shape[1]),dtype=x.dtype);y[jj]=x[ii]*z[:,None];return t,y
@lru_cache(None)
def hop(s,i,j,delta):
 x=basis(s);a=m[x,i];b=m[x,j];ii=np.flatnonzero((a+delta>=0)&(a+delta<=1)&(b-delta>=0)&(b-delta<=1));dest=np.searchsorted(x,x[ii]+delta*(pw[i]-pw[j]));assert np.array_equal(x[dest],x[ii]+delta*(pw[i]-pw[j]));return ii,dest
def H(s,x):
 a=2*m[basis(s)]-1;diag=sum(w*a[:,i]*a[:,j]for i,j,w in ed)
 y=diag[:,None]*x
 for i,j,w in ed:
  for delta in (-1,1):
   ii,jj=hop(s,i,j,delta);y[jj]+=2*w*x[ii]
 return y

def geometry(axis):
 dx,dy=axis
 Q=[(x+dx,y+dy,s)for x,y,s in P];assert set(P).isdisjoint(Q)
 seam=[]
 for i,a in enumerate(P):
  for j,b in enumerate(Q):
   w=couple(a,b)
   if w:seam.append((i,j,w))
 return sorted(seam)
def make_basis(sides,K,relax):
 Bs={}
 for s in (-1,0,1):
  X=np.concatenate([change(0,q,i,s)[1]for i in sides],axis=1)
  if s==0:X-=q@(q.T@X)
  u,sv,v=np.linalg.svd(X,full_matrices=False);k=min(K,int(sum(sv>1e-10)));A=u[:,:k]
  if s==0:A=np.column_stack((q,A))
  if relax:
   Y=H(s,A);Y-=A@(A.T@Y);u,sv,v=np.linalg.svd(Y,full_matrices=False);k=min(relax,int(sum(sv>1e-9)));A=np.column_stack((A,u[:,:k]))
  Bs[s]=A
 return Bs
def screen(axis,K,relax):
 seam=geometry(axis);A=make_basis(sorted({i for i,j,w in seam}),K,relax);B=make_basis(sorted({j for i,j,w in seam}),K,relax)
 ks=[(s,-s)for s in A if -s in B];dim=sum(A[s].shape[1]*B[t].shape[1]for s,t in ks);Hmat=np.zeros((dim,dim));off={};z=0
 for s,t in ks:
  na,nb=A[s].shape[1],B[t].shape[1];off[s,t]=slice(z,z+na*nb);z+=na*nb
  h=A[s].T@H(s,A[s]);k=B[t].T@H(t,B[t]);Hmat[off[s,t],off[s,t]]=np.kron(h,np.eye(nb))+np.kron(np.eye(na),k)
 for s,t in ks:
  for i,j,w in seam:
   for delta in (-1,0,1):
    ss,x=change(s,A[s],i,delta);tt,y=change(t,B[t],j,-delta)
    if (ss,tt)not in off:continue
    Hmat[off[ss,tt],off[s,t]]+=w*(1 if delta==0 else 2)*np.kron(A[ss].T@x,B[tt].T@y)
 assert np.max(abs(Hmat-Hmat.T))<1e-8
 e,w=eigh(Hmat,subset_by_index=[0,0]);print('PAIR SS',axis,K,relax,'seam',len(seam),'dims',[(s,a.shape[1])for s,a in A.items()],dim,float(e[0]/(36*4*DEN)),flush=True)
 return e,w,A,B,off,seam

from collections import defaultdict
# 4×4 local basis from all boundary responses, optimize two-subblock 4×8 then couple two of those.
def getsides():return sorted(set(i for ax in[(3,0),(0,3),(3,-3)] for i,j,w in geometry(ax))|set(j for ax in[(3,0),(0,3),(3,-3)] for i,j,w in geometry(ax)))
def screen_hier(k,relax):
 sides=getsides();Bs=make_basis(sides,k,relax);modes=np.concatenate([np.full(v.shape[1],s)for s,v in Bs.items()]);K=len(modes);off={};z=0
 for s,a in Bs.items():off[s]=slice(z,z+a.shape[1]);z+=a.shape[1]
 Hloc=np.zeros((K,K));O={}
 for s,a in Bs.items():Hloc[off[s],off[s]]=a.T@H(s,a)
 for i in sides:
  for d in(-1,0,1):
   W=np.zeros((K,K))
   for s,a in Bs.items():
    t,x=change(s,a,i,d)
    if t in Bs:W[off[t],off[s]]=Bs[t].T@x
   O[i,d]=W
 seam=geometry((3,0))
 def action(A,T,axis):return np.moveaxis(np.tensordot(A,T,axes=(1,axis)),0,axis)
 def Hpair(T):
  W=action(Hloc,T,0)+action(Hloc,T,1)
  for i,j,w in seam:
   for d in(-1,0,1):W+=w*(1 if d==0 else 2)*action(O[i,d],action(O[j,-d],T,1),0)
  return W
 Hp=np.kron(Hloc,np.eye(K))+np.kron(np.eye(K),Hloc)
 for i,j,w in seam:
  for d in(-1,0,1):Hp+=w*(1 if d==0 else 2)*np.kron(O[i,d],O[j,-d])
 mask=(modes[:,None]+modes[None,:]);ix=np.flatnonzero(mask.ravel()==0);e,v=eigh(Hp[np.ix_(ix,ix)],subset_by_index=[0,0]);Q=np.zeros(K*K);Q[ix]=v[:,0];Q=Q.reshape(K,K)

 # four 18-site triangles placed at (0,0),(3,0),(0,3),(3,3)
 coords=[(0,0),(3,0),(0,3),(3,3)];S=[]
 for u in(0,1):
  for v in(0,1):
   a=coords[u];b=coords[v+2]
   for i,(x,y,s)in enumerate(P):
    for j,(xx,yy,t)in enumerate(P):
     w=couple((x+a[0],y+a[1],s),(xx+b[0],yy+b[1],t))
     if w:S.append((u,v,i,j,w))
 def factors(side):
  order=sorted({(u,i)for u,v,i,j,w in S}if side==0 else{(v,j)for u,v,i,j,w in S})
  F={}
  for s in(-1,0,1):
   X=np.column_stack([action(O[i,s],Q,u).ravel()for u,i in order]+([Q.ravel()]if s==0 else[]))
   U,z,_=np.linalg.svd(X,full_matrices=False);F[s]=U[:,z>1e-10]
  return F
 A=factors(0);B=factors(1);dim=sum(A[s].shape[1]*B[-s].shape[1]for s in A);mat=np.zeros((dim,dim));ss={};z=0
 for s,a in A.items():
  b=B[-s];na,nb=a.shape[1],b.shape[1];ss[s]=slice(z,z+na*nb);z+=na*nb
  ha=a.T@Hp@a;hb=b.T@Hp@b;mat[ss[s],ss[s]]=np.kron(ha,np.eye(nb))+np.kron(np.eye(na),hb)
 for s,a in A.items():
  b=B[-s]
  for u,v,i,j,w in S:
   for d in(-1,0,1):
    if s+d not in A:continue
    ma=A[s+d].T@np.column_stack([action(O[i,d],x.reshape(K,K),u).ravel()for x in a.T])
    mb=B[-s-d].T@np.column_stack([action(O[j,-d],x.reshape(K,K),v).ravel()for x in b.T])
    mat[ss[s+d],ss[s]]+=w*(1 if d==0 else 2)*np.kron(ma,mb)
 assert np.max(abs(mat-mat.T))<1e-8
 ev,w=eigh(mat,subset_by_index=[0,0]);print('HIER SS',k,relax,K,'pair',float(e[0]/(36*4*DEN)),'seam',len(S),'dim',dim,'E',float(ev[0]/(72*4*DEN)),flush=True)

for NUM,DEN in[(1,4),(3,10)]:
 ed=[(i,j,couple(a,b))for i,a in enumerate(P)for j,b in enumerate(P)if i<j and couple(a,b)]
 orig=np.array([sum(1<<i for i in c)for c in combinations(range(N),9)],np.int64);qraw=np.load(p/f'upper_{NUM}_{DEN}.npy');q0=np.zeros(2**N,np.int64);q0[orig]=qraw
 q=q0[basis(0)].astype(float);q=q[:,None]/np.linalg.norm(q)
 print('J',NUM,DEN,flush=True)
 screen_hier(10,0)
