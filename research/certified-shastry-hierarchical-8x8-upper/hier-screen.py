import json,numpy as np
from pathlib import Path
from itertools import product,combinations
from functools import lru_cache
from scipy.linalg import eigh
from fractions import Fraction as F
p=Path('qmbl_shastry_tdl')
N=16;L=W=4
P=list(product(range(4),range(1,5)));IX={x:i for i,x in enumerate(P)}
def couple(p,q):
 x,y=p;i,j=q
 if abs(x-i)+abs(y-j)==1:return 4
 if abs(x-i)==abs(y-j)==1:
  if x%2==0 and y%2==0 and (i-x,j-y)==(1,1):return 5
  if x%2==1 and y%2==1 and (i-x,j-y)==(-1,-1):return 5
  if x%2==1 and y%2==0 and (i-x,j-y)==(1,-1):return 5
  if x%2==0 and y%2==1 and (i-x,j-y)==(-1,1):return 5
 return 0
ed=[(i,j,couple(a,b))for i,a in enumerate(P)for j,b in enumerate(P)if i<j and couple(a,b)]
pw=2**np.arange(N,dtype=np.int64);words=np.arange(2**N,dtype=np.int64);m=(words[:,None]//pw[None,:])%2
@lru_cache(None)
def basis(s):return words[m.sum(axis=1)==s+8]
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
q0=np.load(p/'q.npy');q=q0[basis(0)].astype(float);q=q/np.linalg.norm(q);q=q[:,None]
def geometry(axis):
 X,Y=(8,4)if axis==0 else(4,8);sites=list(product(range(X),range(1,Y+1)));seam=[];check=[set(),set()]
 def loc(a):
  x,y=a;return (x//4 if axis==0 else (y-1)//4),IX[x%4,(y-1)%4+1]
 for k,a in enumerate(sites):
  for b in sites[k+1:]:
   w=couple(a,b)
   if not w:continue
   i,u=loc(a);j,v=loc(b)
   if i==j:check[i].add((*sorted((u,v)),w))
   else:
    if i>j:i,j,u,v=j,i,v,u
    seam.append((u,v,w))
 assert all(set(ed)==c for c in check)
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
 e,w=eigh(Hmat,subset_by_index=[0,0]);print('PAIR SS',axis,K,relax,'seam',len(seam),'dims',[(s,a.shape[1])for s,a in A.items()],dim,float(e[0]/640),flush=True)
 return e,w,A,B,off,seam

from collections import defaultdict
# 4×4 local basis from all boundary responses, optimize two-subblock 4×8 then couple two of those.
sides=[i for i,(x,y)in enumerate(P)if x in(0,3)or y in(1,4)]
def screen_hier(k,relax):
 Bs=make_basis(sides,k,relax);modes=np.concatenate([np.full(v.shape[1],s)for s,v in Bs.items()]);K=len(modes);off={};z=0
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
 seam=geometry(0)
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
 sites=list(product(range(8),range(1,9)));S=[]
 def loc(a):
  x,y=a;return (y-1)//4,x//4,IX[x%4,(y-1)%4+1]
 for i,a in enumerate(sites):
  for b in sites[i+1:]:
   w=couple(a,b)
   if not w:continue
   p,u,j=loc(a);q,v,l=loc(b)
   if p==q:continue
   if p>q:p,q,u,v,j,l=q,p,v,u,l,j
   S.append((u,v,j,l,w))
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
 ev,w=eigh(mat,subset_by_index=[0,0]);print('HIER SS',k,relax,K,'pair',float(e[0]/640),'seam',len(S),'dim',dim,'E',float(ev[0]/1280),flush=True)
for k in(8,12):
 screen_hier(k,0)
