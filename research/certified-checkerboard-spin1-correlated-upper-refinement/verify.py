if not __debug__:raise RuntimeError('Assertions required for rigorous verification; do not use -O')
import json,numpy as np
from pathlib import Path
from itertools import product,combinations
from functools import lru_cache
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator,eigsh
from collections import defaultdict
import sys
p=Path(sys.argv[1]).resolve().parent
import hashlib
assert hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()=='fff148901d16eea969408a4f25b75a5727ac3f7d19bffea1049204b63043aa73'
d=json.loads(Path(sys.argv[1]).read_text());N=12;L=2;W=6;ed=[tuple(z)for z in d['bonds']]
pw=3**np.arange(N-1,-1,-1,dtype=np.int64);words=np.arange(3**N,dtype=np.int64);m=((words[:,None]//pw[None,:])%3)-1
@lru_cache(None)
def basis(s):return words[m.sum(axis=1)==s]
@lru_cache(None)
def mappings(s,i,delta):
 x=basis(s);v=m[x,i]
 if delta==0:return s,np.arange(len(x)),np.arange(len(x)),v
 ii=np.flatnonzero(abs(v+delta)<=1);tt=s+delta;y=basis(tt);dest=np.searchsorted(y,x[ii]+delta*pw[i]);assert np.array_equal(y[dest],x[ii]+delta*pw[i]);return tt,ii,dest,np.ones(len(ii),np.int64)
def change(s,x,i,delta):
 t,ii,jj,z=mappings(s,i,delta);y=np.zeros((len(basis(t)),x.shape[1]),dtype=x.dtype);y[jj]=x[ii]*z[:,None];return t,y
@lru_cache(None)
def hop(s,i,j,delta):
 x=basis(s);a=m[x,i];b=m[x,j];ii=np.flatnonzero((abs(a+delta)<=1)&(abs(b-delta)<=1));dest=np.searchsorted(x,x[ii]+delta*(pw[i]-pw[j]));assert np.array_equal(x[dest],x[ii]+delta*(pw[i]-pw[j]));return ii,dest
def H(s,x):
 a=m[basis(s)];diag=sum(a[:,i]*a[:,j]for i,j in ed)
 y=diag[:,None]*x
 for i,j in ed:
  for delta in (-1,1):
   ii,jj=hop(s,i,j,delta);y[jj]+=x[ii]
 return y
q=np.array(d['q'],dtype=float);assert len(q)==len(basis(0));q=q/np.linalg.norm(q);q=q[:,None]
def geometry(axis):
 X,Y=(4,6)if axis==0 else(2,12);B=[]
 for x,y in product(range(X-1),range(Y-1)):
  if (x+y)%2:
   sq=[(x,y),(x+1,y),(x,y+1),(x+1,y+1)];B.extend(combinations(sq,2))
 # Side bonds on boundary may belong to crossed plaquette outside the rectangle; construct all infinite crossed squares intersect rectangle.
 E=set()
 for x,y in product(range(-1,X),range(-1,Y)):
  if (x+y)%2:
   sq=[(x,y),(x+1,y),(x,y+1),(x+1,y+1)]
   for a,b in combinations(sq,2):
    if 0<=a[0]<X and 0<=a[1]<Y and 0<=b[0]<X and 0<=b[1]<Y:E.add(tuple(sorted((a,b))))
 def loc(a):
  x,y=a;return (x//2 if axis==0 else y//6),(x%2)*6+y%6
 seam=[];check=[set(),set()]
 for a,b in E:
  i,u=loc(a);j,v=loc(b)
  if i==j:check[i].add(tuple(sorted((u,v))))
  else:
   if i>j:i,j,u,v=j,i,v,u
   seam.append((u,v))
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
 seam=geometry(axis);A=make_basis(sorted({i for i,j in seam}),K,relax);B=make_basis(sorted({j for i,j in seam}),K,relax)
 ks=[(s,-s)for s in A if -s in B];dim=sum(A[s].shape[1]*B[t].shape[1]for s,t in ks);Hmat=np.zeros((dim,dim));off={};z=0
 for s,t in ks:
  na,nb=A[s].shape[1],B[t].shape[1];off[s,t]=slice(z,z+na*nb);z+=na*nb
  h=A[s].T@H(s,A[s]);k=B[t].T@H(t,B[t]);Hmat[off[s,t],off[s,t]]=np.kron(h,np.eye(nb))+np.kron(np.eye(na),k)
 for s,t in ks:
  for i,j in seam:
   for delta in (-1,0,1):
    ss,x=change(s,A[s],i,delta);tt,y=change(t,B[t],j,-delta)
    if (ss,tt)not in off:continue
    Hmat[off[ss,tt],off[s,t]]+=np.kron(A[ss].T@x,B[tt].T@y)
 assert np.max(abs(Hmat-Hmat.T))<1e-8
 e,w=eigh(Hmat,subset_by_index=[0,0]);print('PAIR SPIN1',axis,K,relax,'seam',len(seam),'dims',[(s,a.shape[1])for s,a in A.items()],dim,float(e[0]/24),flush=True)
 return e,w,A,B,off,seam

# Strict frozen local integer factor definition, base from credited previous exact q, no new numeric q trust.
from fractions import Fraction as F
from math import isqrt,ceil
import hashlib
def rounded(z,k):
 return (1 if z>=0 else -1)*((abs(int(z))+(1<<(k-1)))>>k)
q=np.array([rounded(x,24)for x in d['q']],dtype=np.int64)[:,None]
assert np.any(q)
def factors(sides,relax):
 out={}
 for s in (-1,0,1):
  X=np.concatenate([change(0,q,i,s)[1]for i in sides],axis=1)
  if s==0:X=np.column_stack([q,X])
  if relax:
   assert 3*len(ed)*int(np.abs(X).max())<2**63
   Y=H(s,X);X=np.column_stack((X,Y))
  out[s]=X
 return out
def orth(X):
 a=np.linalg.norm(X.astype(float),axis=0)
 assert np.all(a>0)
 B=X/a;u,sv,v=np.linalg.svd(B,full_matrices=False);k=sv>1e-10
 T=(v[k].T/sv[k])/a[:,None]
 return u[:,k],T
def propose(relax):
 seam=geometry(0);AI=factors(sorted({i for i,j in seam}),relax);BI=factors(sorted({j for i,j in seam}),relax)
 A={};B={};Ta={};Tb={}
 for s in AI:A[s],Ta[s]=orth(AI[s]);B[s],Tb[s]=orth(BI[s])
 ks=[(s,-s)for s in A if -s in B];dim=sum(A[s].shape[1]*B[t].shape[1]for s,t in ks);Hmat=np.zeros((dim,dim));off={};z=0
 for s,t in ks:
  na,nb=A[s].shape[1],B[t].shape[1];off[s,t]=slice(z,z+na*nb);z+=na*nb
  h=A[s].T@H(s,A[s]);k=B[t].T@H(t,B[t]);Hmat[off[s,t],off[s,t]]=np.kron(h,np.eye(nb))+np.kron(np.eye(na),k)
 for s,t in ks:
  for i,j in seam:
   for delta in (-1,0,1):
    ss,x=change(s,A[s],i,delta);tt,y=change(t,B[t],j,-delta)
    if (ss,tt)not in off:continue
    Hmat[off[ss,tt],off[s,t]]+=np.kron(A[ss].T@x,B[tt].T@y)
 assert np.max(abs(Hmat-Hmat.T))<1e-8
 e,w=eigh(Hmat,subset_by_index=[0,0]);v=w[:,0];raw={s:Ta[s]@v[off[s,t]].reshape(A[s].shape[1],B[t].shape[1])@Tb[t].T for s,t in ks}
 mx=max(np.max(np.abs(a))for a in raw.values());C={s:np.rint(a/mx*2**40).astype(np.int64).tolist()for s,a in raw.items()}
 print('PROPOSE',relax,dim,float(e[0]/24),flush=True)
 return dict(relax=relax,shift=24,q_sha=hashlib.sha256(q.astype('<i8').tobytes()).hexdigest(),seam=seam,coefficients=C,base_path='checkerboard_S1_2x6.json')
def gram(A,B):
 assert A.dtype==B.dtype==np.int64
 def mxnorm(X):
  if int(abs(X).max())**2*X.shape[0]<2**63:return int((X*X).sum(axis=0).max())
  return max(sum(int(x)**2 for x in v)for v in X.T)
 lim=isqrt(mxnorm(A)*mxnorm(B));assert lim<2**63
 if lim<=2**53:
  C=A.T.astype(float)@B.astype(float);assert np.all(C==np.rint(C));C=C.astype(np.int64)
 else:C=A.T@B
 return C.astype(object)
def bil(Cd,Cs,MA,MB):return sum(int(a)*int(b)for a,b in zip(Cd.flat,(MA@Cs@MB.T).flat))
def verify(rec):
 assert rec['shift']==24 and rec['q_sha']==hashlib.sha256(q.astype('<i8').tobytes()).hexdigest()
 seam=geometry(0);assert [list(x)for x in seam]==[list(x)for x in rec['seam']]
 A=factors(sorted({i for i,j in seam}),rec['relax']);B=factors(sorted({j for i,j in seam}),rec['relax'])
 C={int(s):np.array(v,dtype=object)for s,v in rec['coefficients'].items()};assert np.array_equal(q,q[::-1]);assert np.array_equal(C[-1],C[1]);sg=np.tile(np.array([1]+[-1]*6),2);assert np.array_equal(C[0],C[0]*sg[:,None]*sg[None,:]);norm=energy=0
 for s,c in C.items():
  t=-s;assert c.shape==(A[s].shape[1],B[t].shape[1])and all(type(x)==int for x in c.flat)
  assert 3*len(ed)*int(np.abs(A[s]).max())<2**63 and 3*len(ed)*int(np.abs(B[t]).max())<2**63
  ga=gram(A[s],A[s]);gb=gram(B[t],B[t]);ha=gram(A[s],H(s,A[s]));hb=gram(B[t],H(t,B[t]))
  assert np.array_equal(ha,ha.T)and np.array_equal(hb,hb.T)
  norm+=bil(c,c,ga,gb);energy+=bil(c,c,ha,gb)+bil(c,c,ga,hb)
 e0=energy
 for s,c in C.items():
  t=-s
  for i,j in seam:
   for delta in (-1,0,1):
    ss,x=change(s,A[s],i,delta);tt,y=change(t,B[t],j,-delta)
    if ss not in C:continue
    assert tt==-ss
    energy+=bil(C[ss],c,gram(A[ss],x),gram(B[tt],y))
 assert norm>0;raw=F(energy,24*norm);up=F(ceil(raw*10**9),10**9)
 print('EXACT',norm,energy,e0,raw,up,float(up),flush=True)
 assert up<F(-1511925817,10**9)
 return dict(norm=str(norm),energy=str(energy),internal=str(e0),raw=str(raw),upper=str(up))

r=json.loads(Path(sys.argv[2]).read_text());result=verify(r);assert result==r['result'];print('PASS frozen exact witness')
