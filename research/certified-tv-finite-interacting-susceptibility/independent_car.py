#!/usr/bin/env python3
"""Independent full integer CAR per-bond product identity at literal physical lattice shapes.
Diagnostic ranks only; algebra universal by CAR."""
import numpy as np
from scipy.sparse import csr_matrix,diags,eye
from itertools import product,combinations
def chk(x):
 if not x:raise ArithmeticError('independent exact identity')
def comm(a,b):return a@b-b@a
def eq(a,b):
 x=(a-b).tocsr();x.eliminate_zeros();chk(x.nnz==0)
def geom(a,b,mode,rank):
 coords=list(product(range(a),range(b)));N=len(coords);ix={p:i for i,p in enumerate(coords)}
 # Unlike author's directed adjacency generator, build literal unordered positive edges once.
 Ed=set()
 for i,(x,y) in enumerate(coords):
  for dx,dy in [(1,0)]+([(0,1)]if b>1 else []):
   j=ix[((x+dx)%a,(y+dy)%b)];Ed.add(tuple(sorted((i,j))))
 A=np.zeros((N,N),np.int64)
 for i,j in Ed:A[i,j]=A[j,i]=1
 z=4 if b>1 else 2;chk(len(Ed)==N*z//2 and np.all(A.sum(axis=1)==z))
 f=np.array([(-1)**((x+y if mode=='Q' else x))for x,y in coords],np.int64);chk(f.sum()==0)
 h=-A;F=np.diag(f);delta=F@h@F-h;L=comm(h,F);z0=4 if b>1 and mode=='Q' else 2;w4=36 if z0==4 else 6
 D2=delta@delta;D4=D2@D2
 chk(np.all(np.diag(D2)==4*z0) and np.all(np.diag(D4)==16*w4))
 chk(np.array_equal(comm(F,L),2*delta) and np.array_equal(-comm(L,comm(h,L)),2*D2@delta))
 # exact local rank-one site commutators unscaled by sqrt(N), factor from J=iL.
 for i in range(N):
  E=np.zeros_like(A);E[i,i]=1
  u=L[:,i];v=D2[:,i]
  C=comm(L,E);W=-comm(L,comm(E,L))
  chk(u[i]==0 and int(u@u)==4*z0 and int(v@v)==16*w4 and int(u@v)==0)
  chk(np.array_equal(C,np.outer(u,E[:,i])+np.outer(E[:,i],u)))
  chk(np.array_equal(W,2*np.outer(u,u)-np.outer(v,E[:,i])-np.outer(E[:,i],v)))
  chk(int(np.trace(C))==int(np.trace(W))==0)
 if rank is None:
  print('literal one-body shape',a,b,mode,'PASS',flush=True);return
 states=[sum(1<<i for i in x)for x in combinations(range(N),rank)];ind={x:i for i,x in enumerate(states)};dim=len(states)
 # Independent direct between-sites parity for c_i† c_j, not sequential annihilation/creation implementation.
 def lift(M):
  rr=[];cc=[];vv=[]
  nz=[(int(i),int(j),int(M[i,j]))for i,j in zip(*np.nonzero(M))]
  for q,s in enumerate(states):
   for i,j,v in nz:
    if i==j:
     if s>>i&1:rr.append(q);cc.append(q);vv.append(v)
     continue
    if not(s>>j&1) or (s>>i&1):continue
    lo,hi=sorted((i,j))
    mask=((1<<hi)-1)^((1<<(lo+1))-1)
    sg=(-1)**((s&mask).bit_count())
    t=s^(1<<i)^(1<<j)
    rr.append(ind[t]);cc.append(q);vv.append(v*sg)
  return csr_matrix((vv,(rr,cc)),shape=(dim,dim),dtype=np.int64)
 H=lift(h);J=lift(L);O=lift(F)
 eq(comm(O,comm(H,O)),lift(2*delta))
 eq(-comm(J,comm(H,J)),lift(2*D2@delta))
 Z=[];C=[];M=[]
 for i in range(N):
  Z_i=diags([2*((s>>i)&1)-1 for s in states],dtype=np.int64,format='csr')
  E=np.zeros_like(A);E[i,i]=1
  C_i=comm(J,Z_i);M_i=-comm(J,comm(Z_i,J))
  eq(C_i,lift(2*comm(L,E)));eq(M_i,lift(-2*comm(L,comm(E,L))))
  Z.append(Z_i);C.append(C_i);M.append(M_i)
 # Fully independent product commutator for EACH interaction bond, no cancellation among bonds.
 center=csr_matrix(H.shape,dtype=np.int64);Dphys=csr_matrix(H.shape,dtype=np.int64)
 for i,j in Ed:
  zz=Z[i]@Z[j]
  eq(-comm(J,comm(zz,J)),M[i]@Z[j]+Z[i]@M[j]+2*C[i]@C[j])
  center+=zz
  Dphys+=diags([((s>>i)&1)*((s>>j)&1)for s in states],dtype=np.int64,format='csr')
 # Four-times centered identity: exact fixed rank constant removed; full interaction same M3.
 eq(center,4*Dphys+(len(Ed)-2*z*rank)*eye(dim,dtype=np.int64,format='csr'))
 eq(-comm(J,comm(center,J)),-4*comm(J,comm(Dphys,J)))
 print('direct ordered CAR parity-between',a,b,mode,'rank',rank,'dim',dim,'all',len(Ed),'per-bond identities PASS',flush=True)
for args in [(6,1,'Q',3),(32,1,'Q',2),(8,8,'Q',2),(8,8,'stripe',2),(10,10,'Q',None),(10,10,'stripe',None)]:
 geom(*args)
