"""Reusable real integer MPS transfer in nonorthogonal local bases.
No approximation: FLINT arbitrary integers, optional exact virtual/physical charge blocking.
"""
import numpy as np
from flint import fmpz_mat
from collections import defaultdict
def F(X):
 X=np.asarray(X,dtype=object)
 assert X.ndim==2 and all(isinstance(z,(int,np.integer)) for z in X.flat)
 return fmpz_mat(X.shape[0],X.shape[1],[int(x)for x in X.flat])
def groups(q):
 q=np.array(q,dtype=int)
 return {int(m):np.flatnonzero(q==m)for m in np.unique(q)}
def array(O):
 return np.array([int(z)for z in O.entries()],dtype=object).reshape(O.nrows(),O.ncols())
def validate(A,B,qa,qb,physical,mpo,metric):
 N=len(A);d=len(physical)
 assert N>0 and len(B)==len(mpo)==N and len(qa)==len(qb)==N+1
 assert len(qa[0])==len(qa[-1])==len(qb[0])==len(qb[-1])==1 and qa[0]==qa[-1]==qb[0]==qb[-1]==[0]
 # Charge metadata are exact small integers; guard NumPy int64 sums used by masks.
 assert all(isinstance(q,(int,np.integer)) and abs(int(q))<2**61 for q in physical)
 assert all(isinstance(q,(int,np.integer)) and abs(int(q))<2**61 for qq in (qa,qb) for v in qq for q in v)
 assert metric.nrows()==metric.ncols()==d
 for TT,qq in [(A,qa),(B,qb)]:
  for k,T in enumerate(TT):
   T=np.asarray(T,dtype=object);assert T.shape==(len(qq[k]),d,len(qq[k+1]))
   assert all(isinstance(v,(int,np.integer))for v in T.flat)
   m=np.array(qq[k])[:,None,None]+np.array(physical)[None,:,None]==np.array(qq[k+1])[None,None,:]
   assert not np.any(T[~m])
 for k,(dl,dr,W) in enumerate(mpo):
  assert dl==(1 if k==0 else mpo[k-1][1]) and (k!=N-1 or dr==1)
  for l,r,O in W:assert 0<=l<dl and 0<=r<dr and O.nrows()==O.ncols()==d

def dense(A,B,qa,qb,physical,mpo,metric,progress=None):
 validate(A,B,qa,qb,physical,mpo,metric)
 def plan(a,b):
  la,d,ra=a.shape;lb,d2,rb=b.shape;assert d==d2
  return la,lb,d,ra,rb,F(a.reshape(la*d,ra)).transpose(),F(b.reshape(lb,d*rb))
 def first(E,p):
  la,lb,d,ra,rb,At,B=p;X=E*B;x=X.entries()
  return fmpz_mat(d,la*rb,[x[a*d*rb+i*rb+b]for i in range(d)for a in range(la)for b in range(rb)])
 def finish(X,O,p):
  la,lb,d,ra,rb,At,B=p;Y=O*X;y=Y.entries()
  return At*fmpz_mat(la*d,rb,[y[i*la*rb+a*rb+b]for a in range(la)for i in range(d)for b in range(rb)])
 E=[fmpz_mat(1,1,[1])];n=fmpz_mat(1,1,[1])
 for k,(dl,dr,W)in enumerate(mpo):
  p=plan(A[k],B[k]);la,lb,d,ra,rb,At,Bb=p;En=[fmpz_mat(ra,rb)for _ in range(dr)];cache={}
  for l,r,O in W:
   if l not in cache:cache[l]=first(E[l],p)
   En[r]+=finish(cache[l],O,p)
  E=En;n=finish(first(n,p),metric,p)
  if progress:progress(k+1,len(A))
 return int(n[0,0]),int(E[0][0,0])

def charge_sparse(A,B,qa,qb,physical,mpo,metric,progress=None):
 validate(A,B,qa,qb,physical,mpo,metric);pg=groups(physical)
 op_cache={}
 def split(O):
  # Identity of immutable local FLINT operator objects is a safe cache key here.
  key=id(O)
  if key not in op_cache:
   X=array(O);op_cache[key]={(i,j):F(X[np.ix_(I,J)])for i,I in pg.items()for j,J in pg.items()if np.any(X[np.ix_(I,J)])}
  return op_cache[key]
 mp=[(l,r,[(a,b,split(O))for a,b,O in W])for l,r,W in mpo];G=split(metric)
 def plans(T,q0,q1,bra):
  gl=groups(q0);gr=groups(q1);out={};count=0
  for ql,I in gl.items():
   for m,P in pg.items():
    qr=ql+m
    if qr not in gr:continue
    J=gr[qr];X=T[np.ix_(I,P,J)]
    c=np.count_nonzero(X);count+=c
    if not c:continue
    l,d,r=X.shape
    out[ql,m]=(l,d,r,F(X.reshape(l*d,r)).transpose()if bra else F(X.reshape(l,d*r)))
  assert count==np.count_nonzero(T)
  return out
 def transfer(env,ops,L,R,cache,label,out):
  for (qa,qb),E in env.items():
   if E.is_zero():continue
   for (mi,mj),O in ops.items():
    if (qa,mi)not in L or (qb,mj)not in R:continue
    la,di,ra,At=L[qa,mi];lb,dj,rb,B=R[qb,mj]
    key=(label,qa,qb,mj)
    if key not in cache:
     X=E*B;x=X.entries()
     cache[key]=fmpz_mat(dj,la*rb,[x[a*dj*rb+i*rb+b]for i in range(dj)for a in range(la)for b in range(rb)])
    X=cache[key];Y=O*X;y=Y.entries()
    ans=At*fmpz_mat(la*di,rb,[y[i*la*rb+a*rb+b]for a in range(la)for i in range(di)for b in range(rb)])
    o=(qa+mi,qb+mj)
    if o in out:out[o]+=ans
    else:out[o]=ans
 E=[{(0,0):fmpz_mat(1,1,[1])}];n={(0,0):fmpz_mat(1,1,[1])}
 for k,(dl,dr,W)in enumerate(mp):
  L=plans(A[k],qa[k],qa[k+1],True);R=plans(B[k],qb[k],qb[k+1],False);En=[{}for _ in range(dr)];cache={}
  for l,r,O in W:transfer(E[l],O,L,R,cache,l,En[r])
  E=En;nn={};transfer(n,G,L,R,{},0,nn);n=nn
  if progress:progress(k+1,len(A))
 assert set(n)<={(0,0)} and len(E)==1 and set(E[0])<={(0,0)}
 return int(n[(0,0)][0,0])if n else 0,int(E[0][(0,0)][0,0])if E[0]else 0
