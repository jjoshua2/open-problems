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


NUM,DEN=3,10
ed=[(i,j,couple(a,b))for i,a in enumerate(P)for j,b in enumerate(P)if i<j and couple(a,b)]
orig=np.array([sum(1<<i for i in c)for c in combinations(range(N),9)],np.int64);qraw=np.load(p/f'upper_{NUM}_{DEN}.npy');q0=np.zeros(2**N,np.int64);q0[orig]=qraw
from math import isqrt,ceil
import hashlib,sys
assert __debug__
SCALE=2**20;BITS=20
def rnd(x,b):
 assert x.dtype==np.int64 and int(np.abs(x).max())+(1<<(b-1))<2**63
 return np.sign(x)*((np.abs(x)+(1<<(b-1)))>>b)
Qbase=rnd(q0[basis(0)].astype(np.int64),10)[:,None]
par=1 if np.array_equal(Qbase,Qbase[::-1]) else -1
assert np.array_equal(Qbase,par*Qbase[::-1])
sides=sorted(set(i for ax in[(3,0),(0,3),(3,-3)] for i,j,w in geometry(ax))|set(j for ax in[(3,0),(0,3),(3,-3)] for i,j,w in geometry(ax)))
def raw(s):return np.concatenate([change(0,Qbase,i,s)[1]for i in sides],axis=1)
def transform_proposal():
 T={}
 for s in(0,1):
  A=raw(s);u,sv,v=np.linalg.svd(A.astype(float),full_matrices=False);keep=sv>1
  prop=(v[keep].T/sv[keep])*SCALE
  T[str(s)]=np.rint(prop*2**BITS).astype(np.int64).tolist()
 return T
def local_basis(T):
 B={}
 for s in(0,1):
  A=raw(s);X=np.array(T[str(s)],np.int64)
  assert X.shape[0]==len(sides)and len(sides)*int(abs(A).max())*int(abs(X).max())<2**63
  B[s]=rnd(A@X,BITS)
 B[0]=np.column_stack([Qbase,B[0]])
 assert np.array_equal(B[0][::-1],B[0]*np.array([par]+[-par]*(B[0].shape[1]-1))[None,:])
 B[-1]=B[1][::-1].copy()
 return B
def gram(A,B):
 assert A.dtype==B.dtype==np.int64
 def n(x):
  if int(abs(x).max())**2*len(x)<2**63:return int((x*x).sum(axis=0).max())
  return max(sum(int(i)**2 for i in v)for v in x.T)
 assert isqrt(n(A)*n(B))<2**63
 return A.T@B
def matrices(T):
 B=local_basis(T);M=np.concatenate([np.full(B[s].shape[1],s)for s in(-1,0,1)]);K=len(M);assert K<=55
 off={};z=0
 for s in(-1,0,1):a=B[s];off[s]=slice(z,z+a.shape[1]);z+=a.shape[1]
 G=np.zeros((K,K),np.int64);h=G.copy();O={}
 for s,a in B.items():
  assert 5*sum(w for i,j,w in ed)*int(abs(a).max())<2**63
  G[off[s],off[s]]=gram(a,a);h[off[s],off[s]]=gram(a,H(s,a))
 for i in sides:
  for d in(-1,0,1):
   W=np.zeros((K,K),np.int64)
   for s,a in B.items():
    t,x=change(s,a,i,d)
    if t in B:W[off[t],off[s]]=gram(B[t],x)
   O[i,d]=W
 assert np.array_equal(h,h.T)and np.array_equal(G,G.T)
 # local flip permutation and signs
 a=B[-1].shape[1];b=B[0].shape[1];assert B[1].shape[1]==a;j=np.r_[np.arange(a+b,K),np.arange(a,a+b),np.arange(a)];sg=np.array([1]*a+[par]+[-par]*(b-1)+[1]*a)
 assert np.array_equal(M[j],-M)and np.array_equal(G[np.ix_(j,j)],G*sg[:,None]*sg[None,:])
 assert np.array_equal(h[np.ix_(j,j)],h*sg[:,None]*sg[None,:])
 for i in sides:
  assert np.array_equal(O[i,0][np.ix_(j,j)],-O[i,0]*sg[:,None]*sg[None,:])and np.array_equal(O[i,1][np.ix_(j,j)],O[i,-1]*sg[:,None]*sg[None,:])
 return B,M,j,sg,G,h,O

def second_seam():
 coords=[(0,0),(3,0),(0,3),(3,3)];S=[]
 for u in(0,1):
  for v in(0,1):
   a=coords[u];b=coords[v+2]
   for i,(x,y,s)in enumerate(P):
    for j,(xx,yy,t)in enumerate(P):
     w=couple((x+a[0],y+a[1],s),(xx+b[0],yy+b[1],t))
     if w:S.append((u,v,i,j,w))
 return sorted(S)
T=transform_proposal();B,M,j,sg,G,HH,O=matrices(T);K=len(M);S=second_seam();seam=geometry((3,0));assert len(seam)==10 and len(S)==30
mask=M[:,None]+M[None,:];flips=sg[:,None]*sg[None,:]
def first_pair_proposal():
 g=G.astype(float)/SCALE**2;h=HH.astype(float)/SCALE**2
 sm=np.kron(g,g);hm=np.kron(h,g)+np.kron(g,h)
 for i,j,w in seam:
  for d in(-1,0,1):hm+=w*(1 if d==0 else 2)*np.kron(O[i,d].astype(float)/SCALE**2,O[j,-d].astype(float)/SCALE**2)
 idx=np.flatnonzero(mask.ravel()==0);sm=sm[np.ix_(idx,idx)];hm=hm[np.ix_(idx,idx)]
 e,V=eigh(sm);assert min(e)>0;X=V/np.sqrt(e);ev,v=eigh(X.T@hm@X,subset_by_index=[0,0]);q=np.zeros(K*K);q[idx]=X@v[:,0];q=np.rint(q*SCALE).astype(np.int64).reshape(K,K)
 return q,float(ev[0]/(36*4*DEN))
C0,ep=first_pair_proposal();rev=C0[np.ix_(j,j)]*flips;pp=1 if np.vdot(C0,rev)>=0 else -1;C0=C0+pp*rev
assert np.array_equal(C0[np.ix_(j,j)],pp*C0*flips)
print('first pair',ep,'parity',pp,flush=True)
def action(A,T,axis):return np.moveaxis(np.tensordot(A,T,axes=(1,axis)),0,axis)
def response(T,u,i,d):
 A=rnd(O[i,d],16);assert K*int(abs(A).max())*int(abs(T).max())<2**63
 return rnd(action(A,T,u),24)
orders=[sorted({(u,i)for u,v,i,j,w in S}),sorted({(v,j)for u,v,i,j,w in S})]
def factors(order):
 D={}
 for s in(-1,0,1):
  X=np.stack(([C0]if s==0 else[])+[response(C0,u,i,s)for u,i in order],axis=-1);assert np.all(X[mask!=s]==0);D[s]=X
 assert np.array_equal(D[-1][np.ix_(j,j)],pp*D[1]*flips[...,None])
 zz=np.array([pp]+[-pp]*len(order));assert np.array_equal(D[0][np.ix_(j,j)],D[0]*flips[...,None]*zz)
 return D
A=factors(orders[0]);B=factors(orders[1]);X=np.concatenate([A[s]for s in(-1,0,1)]+[B[s]for s in(-1,0,1)],axis=-1);Q=X.reshape(K*K,-1);n,nr=Q.shape
assert int(abs(Q).max())**2*n<2**63
# Exact CRT for local superblock matrix elements, using only exact integer-representable BLAS dot products.
def primes():
 p=2**23-3
 while True:
  if all(p%i for i in range(3,isqrt(p)+1,2)):yield p
  p-=2
def element(ops):
 B=int(np.sum(Q*Q,axis=0,dtype=np.int64).max())
 for O in ops:B*=max(max(sum(abs(int(x))for x in y)for y in O),max(sum(abs(int(x))for x in y)for y in O.T))
 mod=1;res=np.zeros((nr,nr),dtype=object)
 for p in primes():
  assert K*(p-1)**2<2**53
  Qp=Q%p;U=Qp.reshape(X.shape).astype(float)
  for axis,O in enumerate(ops):
   mat=(O%p).astype(float);raw=action(mat,U,axis)
   assert np.all(raw==np.rint(raw));U=(raw.astype(np.int64)%p).astype(float)
  U=U.reshape(n,nr).astype(np.int64)
  # n=1369; p²*n <2^63, all partial products and sums bounded.
  assert n*(p-1)**2<2**63
  Dm=(Qp.T@U)%p
  step=((Dm.astype(object)-res)%p*pow(mod,-1,p))%p;res+=mod*step;mod*=p
  if mod>2*B:break
 for a in range(nr):
  for b in range(nr):
   if res[a,b]>mod//2:res[a,b]-=mod
   assert abs(res[a,b])<=B
 return res
def one(i,O0):return element([O0 if k==i else G for k in range(2)])
Gram=element([G,G]);Hmat=one(0,HH)+one(1,HH)
for i,j,w in seam:
 for d in(-1,0,1):Hmat+=w*(1 if d==0 else 2)*element([O[i,d],O[j,-d]])
assert np.array_equal(Gram,Gram.T)and np.array_equal(Hmat,Hmat.T)
idx={};z=0
for block,arr in [('A',A),('B',B)]:
 for s in(-1,0,1):r=arr[s].shape[-1];idx[block,s]=slice(z,z+r);z+=r
assert z==nr
def sub(M,a,b):return M[idx[a],idx[b]]
ks=[(s,-s)for s in A];dim=sum(A[s].shape[-1]*B[t].shape[-1]for s,t in ks);off={};z=0
sm=np.zeros((dim,dim),dtype=object);hm=sm.copy()
for s,t in ks:
 a,b=A[s].shape[-1],B[t].shape[-1];off[s,t]=slice(z,z+a*b);z+=a*b
 sl=off[s,t];ga=sub(Gram,('A',s),('A',s));gb=sub(Gram,('B',t),('B',t))
 sm[sl,sl]+=np.kron(ga,gb);hm[sl,sl]+=np.kron(sub(Hmat,('A',s),('A',s)),gb)+np.kron(ga,sub(Hmat,('B',t),('B',t)))
@lru_cache(None)
def seam_one(u,i,d):return one(u,O[i,d])
for u,v,i,j,w in S:
 for d in(-1,0,1):
  a=seam_one(u,i,d);b=seam_one(v,j,-d)
  for s,t in ks:
   ss,tt=s+d,t-d
   if (ss,tt)not in off:continue
   hm[off[ss,tt],off[s,t]]+=w*(1 if d==0 else 2)*np.kron(sub(a,('A',ss),('A',s)),sub(b,('B',tt),('B',t)))
assert np.array_equal(hm,hm.T)and np.array_equal(sm,sm.T)
def propose():
 scale=float(max(abs(x)for x in sm.flat));S=sm.astype(float)/scale;H=hm.astype(float)/scale
 e,V=eigh(S);keep=e>1e-10;T=V[:,keep]/np.sqrt(e[keep]);v,w=eigh(T.T@H@T,subset_by_index=[0,0]);x=T@w[:,0]
 C={s:x[off[s,t]].reshape(A[s].shape[-1],B[t].shape[-1])for s,t in ks};mx=max(np.max(abs(c))for c in C.values());C={s:np.rint(c/mx*2**35).astype(np.int64)for s,c in C.items()}
 C[-1]=C[-1]+C[1];C[1]=C[-1].copy();a=np.array([1]+[-1]*len(orders[0]));b=np.array([1]+[-1]*len(orders[1]));C[0]=C[0]*(1+a[:,None]*b[None,:])
 print('PROPOSE',float(v[0]/(72*4*DEN)),flush=True)
 return {str(s):c.tolist()for s,c in C.items()}
def verify(c):
 C={int(s):np.array(v,dtype=object)for s,v in c.items()};assert np.array_equal(C[-1],C[1])
 a=np.array([1]+[-1]*len(orders[0]));b=np.array([1]+[-1]*len(orders[1]));assert np.array_equal(C[0],C[0]*a[:,None]*b[None,:])
 for s,t in ks:assert C[s].shape==(A[s].shape[-1],B[t].shape[-1])and all(type(x)==int for x in C[s].flat)
 q=np.concatenate([C[s].ravel()for s,t in ks]);D=sum(int(x)*int(y)for x,y in zip(q,sm@q));E=sum(int(x)*int(y)for x,y in zip(q,hm@q));assert D>0
 raw=F(E,72*4*DEN*D);upper=F(ceil(raw*10**9),10**9);assert upper<(F(-423022120,10**9)if DEN==4 else F(-413004791,10**9))
 print('EXACT',D,E,raw,upper,float(upper),flush=True)
 return dict(norm=str(D),energy=str(E),raw=str(raw),upper=str(upper))
c=propose();r=verify(c)
print('WITNESS',json.dumps(dict(T=T,C0=C0.tolist(),pp=int(pp),coefficients=c,result=r,J=str(F(NUM,DEN)),source_sha=hashlib.sha256((p/f'upper_{NUM}_{DEN}.npy').read_bytes()).hexdigest()),separators=(',',':')),flush=True)
