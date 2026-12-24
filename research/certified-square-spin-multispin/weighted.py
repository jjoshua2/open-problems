"""Weighted local operator gauge for square-lattice Heisenberg and J1J2."""
from itertools import combinations,product
from collections import Counter,defaultdict
from fractions import Fraction as F
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
import json,sys
pos=list(product(range(4),repeat=2));idx={p:i for i,p in enumerate(pos)}
def mask(a):return sum(1<<i for i in a)
b=np.array([mask(a) for a in combinations(range(16),8)],dtype=np.int64);lookup=np.full(2**16,-1,dtype=np.int64);lookup[b]=np.arange(len(b))
perms=[]
for sw,sx,sy in product((False,True),repeat=3):
 p=[]
 for x,y in pos:
  if sw:x,y=y,x
  if sx:x=3-x
  if sy:y=3-y
  p.append(idx[x,y])
 perms.append(p)
def orbit(i,j):return min(tuple(sorted((p[i],p[j]))) for p in perms)
def disp(i,j):return tuple(sorted(abs(a-c) for a,c in zip(pos[i],pos[j])))
classes=defaultdict(list)
for i,j in combinations(range(16),2):classes[disp(i,j),orbit(i,j)].append((i,j))
keys=sorted(classes);groups=sorted(set(d for d,o in keys));counts=np.array([len(classes[k]) for k in keys]);W=np.array([[counts[i] if k[0]==g else 0 for i,k in enumerate(keys)] for g in groups]);
def build():
 A=[]
 for k in keys:
  rows=[];cols=[];vals=[];diag=np.zeros(len(b),dtype=np.int64)
  for i,j in classes[k]:
   neq=(((b>>i)^(b>>j))&1).astype(bool);diag+=1-2*neq;src=np.where(neq)[0];rows.extend(lookup[b[src]^((1<<i)|(1<<j))]);cols.extend(src);vals.extend([2]*len(src))
  rows.extend(range(len(b)));cols.extend(range(len(b)));vals.extend(diag);M=coo_matrix((vals,(rows,cols)),shape=(len(b),)*2,dtype=np.int64).tocsr();assert (M-M.T).nnz==0;A.append(M)
 return A

def optimize(A,j2):
 target=np.array([24 if g==(0,1) else 24*j2 if g==(1,1) else 0 for g in groups]);weights=np.zeros(len(keys));weights[[k[0]==(0,1) for k in keys]]=1;weights[[k[0]==(1,1) for k in keys]]=24*j2/18
 assert np.max(abs(W@weights-target))<1e-12
 AA=[a.astype(float) for a in A];v=np.random.default_rng(14).standard_normal(len(b)); calls=0
 def fun(p):
  nonlocal v,calls
  M=sum(x*a for x,a in zip(p,AA));y,V=eigsh(M,k=1,which='SA',tol=2e-9,v0=v,maxiter=1000);v=V[:,0];grad=np.array([v@(a@v) for a in AA]);calls+=1
  if calls%10==1:print(j2,calls,y[0]/48,flush=True)
  return -y[0]/48,-grad/48
 res=minimize(fun,weights,jac=True,method='SLSQP',constraints=[{'type':'eq','fun':lambda p:W@p-target,'jac':lambda p:W}],bounds=[(-3,3)]*len(keys),options={'maxiter':80,'ftol':1e-10});print('opt',j2,res.fun,res.success,res.x.tolist(),flush=True)
 q=10000;p=np.rint(res.x*q).astype(np.int64)
 # Restore each exact orbit target using final class weight with smallest count and rounding shared by it.
 from math import gcd
 from functools import reduce
 for gi,g in enumerate(groups):
  ii=np.where(W[gi])[0];c=counts[ii];gc=reduce(gcd,c.tolist());tar=round(target[gi]*q);assert abs(tar-target[gi]*q)<1e-6 and tar%gc==0
  # All counts divisible by minimum for 4x4; if not use exact small integer search.
  k=ii[np.argmin(c)];d=tar-int(W[gi]@p);assert d%counts[k]==0,(g,c,d);p[k]+=d//counts[k]
 assert np.array_equal(W@p,np.rint(target*q).astype(np.int64))
 M=sum(int(x)*a for x,a in zip(p,A));y=eigsh(M.astype(float),k=1,which='SA',tol=1e-10,return_eigenvectors=False)[0];c=int(np.floor(y))-200
 print('certificate proposal',j2,c,q,p.tolist(),float(F(c,48*q)),flush=True);return {'j2':str(j2),'q':q,'p':p.tolist(),'c':c}

def sectors(M):
 X=[idx[3-x,y] for x,y in pos];Y=[idx[x,3-y] for x,y in pos];D=[idx[y,x] for x,y in pos];
 maps=[];ops=[];n=len(b)
 for p in [X,Y,D,None]:
  a=b^65535 if p is None else sum(((b>>i)&1)<<j for i,j in enumerate(p));ind=lookup[a];assert np.all(ind>=0)
  R=coo_matrix((np.ones(n,dtype=np.int64),(ind,np.arange(n))),shape=M.shape).tocsr();assert np.array_equal(ind[ind],np.arange(n));assert (R@M-M@R).nnz==0;maps.append(ind);ops.append(R)
 X,Y,D,Z=ops;assert (X@Y-Y@X).nnz==0 and (D@X@D-Y).nnz==0 and all((Z@R-R@Z).nnz==0 for R in ops[:3]);total=0
 for ex,ey in [(-1,-1),(-1,1),(1,1)]:
  for ed in ((-1,1) if ex==ey else (0,)):
   for ez in (-1,1):
    which=[0,1]+([2] if ed else [])+[3];pa=[ex,ey]+([ed] if ed else [])+[ez];g=[]
    for bits in product((0,1),repeat=len(which)):
     ind=np.arange(n);s=1
     for z,j,sg in zip(bits,which,pa):
      if z:ind=maps[j][ind];s*=sg
     g.append((ind,s))
    visited=set();r=[];cols=[];v=[];nc=0
    for i in range(n):
     if i in visited:continue
     vec=Counter();orb=[int(ind[i]) for ind,s in g];visited.update(orb)
     for a,(_,s) in zip(orb,g):vec[a]+=s
     vec={a:s for a,s in vec.items() if s}
     if not vec:continue
     d=abs(next(iter(vec.values())));assert {abs(w) for w in vec.values()}=={d}
     for a,s in vec.items():r.append(a);cols.append(nc);v.append(s//d)
     nc+=1
    if not nc:continue
    V=coo_matrix((v,(r,cols)),shape=(n,nc),dtype=np.int64).tocsr();assert all((ops[j]@V-s*V).nnz==0 for j,s in zip(which,pa));G=V.T@V;assert G.nnz==nc and np.all(G.diagonal()>0);total+=nc*(2 if ex!=ey else 1)
    yield (ex,ey,ed,ez),(V.T@M@V).toarray()
 assert total==n

def certify(M):
 for sec,Q in sectors(M):
  assert np.array_equal(Q,Q.T);S=2**14
  while int(np.max(np.diag(Q)))*S*S>=2**52:S//=2
  R=np.rint(np.linalg.cholesky(Q.astype(float)-np.eye(len(Q))*50)*S).astype(np.int64);rs=np.zeros(len(R),dtype=np.int64)
  for k in range(0,len(R),256):
   t=R[:,k:k+256];assert int(np.max(abs(t)))**2*t.shape[1]<2**63;z=np.sum(t*t,axis=1);assert np.max(z)<2**53 and np.max(rs)<2**53;rs+=z
  assert np.max(rs)<2**53;rr=R.astype(float);G=rr@rr.T;assert np.array_equal(G,np.rint(G)) and np.max(abs(G))<2**53;assert int(np.max(abs(Q)))*S*S+int(np.max(rs))<2**63;D=Q*S*S-G.astype(np.int64);assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63;margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)));assert margin>0,(sec,margin)
  print('PSD',sec,len(Q),S,int(np.max(rs)),margin,flush=True)

def replay(row,A):
 p=np.array(row['p'],dtype=np.int64);q=row['q'];c=row['c'];j=F(row['j2']);target=[24*q if g==(0,1) else 24*j*q if g==(1,1) else 0 for g in groups];assert list(W@p)==target;M=sum(int(x)*a for x,a in zip(p,A))-c*eye(len(b),dtype=np.int64,format='csr');certify(M);print('PROVEN',row['j2'],F(c,48*q),float(F(c,48*q)),flush=True)
if __name__=='__main__':
 A=build();print('keys',keys,counts.tolist(),flush=True)
 if sys.argv[1]=='verify':
  for row in json.load(open('witnesses.json')):replay(row,A)
 else:
  rows=[]
  for a in sys.argv[1:]:
   row=optimize(A,float(a));replay(row,A);rows.append(row);json.dump(rows,open('witnesses.json','w'),indent=2)
