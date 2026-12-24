"""Original 3x3 weighted Hubbard cluster."""
from itertools import product,combinations
from collections import Counter
from scipy.sparse import csr_matrix,coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
import numpy as np
from fractions import Fraction as F
import json,time
pos=[divmod(i,3) for i in range(9)]
def mask(a):return sum(1<<i for i in a)
def basis(ne):
 u=(ne+1)//2;d=ne//2;n=9
 return list(product((mask(a) for a in combinations(range(n),u)),(mask(a) for a in combinations(range(n),d))))
def geometry():
 E=[(i,j,0 if 4 in (i,j) else 1) for i,j in combinations(range(9),2) if sum(abs(a-b) for a,b in zip(pos[i],pos[j]))==1]
 U=[int(x==1)+int(y==1) for x,y in pos]
 return E,U
def build():
 E,U=geometry();B={}
 for ne in range(19):
  b=basis(ne);idx={s:i for i,s in enumerate(b)}
  rows=[[] for _ in range(8)];cols=[[] for _ in rows];vals=[[] for _ in rows]
  def add(t,i,j,v):
   if v:rows[t].append(i);cols[t].append(j);vals[t].append(v)
  for k,(a,d) in enumerate(b):
   for i,t in enumerate(U):
    ni=(a>>i)&1;mi=(d>>i)&1
    add(2+t,k,k,ni*mi);add(5+t,k,k,-(ni+mi))
   for i,j,t in E:
    mm=(1<<i)|(1<<j);between=((1<<j)-1)^((1<<(i+1))-1)
    if ((a>>i)^(a>>j))&1:add(t,idx[(a^mm,d)],k,-(-1)**(a&between).bit_count())
    if ((d>>i)^(d>>j))&1:add(t,idx[(a,d^mm)],k,-(-1)**(d&between).bit_count())
  B[ne]=[coo_matrix((v,(r,c)),shape=(len(b),)*2,dtype=np.int64).tocsr() for r,c,v in zip(rows,cols,vals)]
  assert all((a-a.T).nnz==0 for a in B[ne])
 return B
def optimize(B,density=.875,p0=None):
 groups=sorted(B);mats={h:[a.astype(float) for a in B[h]] for h in groups}
 rng=np.random.default_rng(41);starts={h:rng.standard_normal(B[h][0].shape[0]) for h in groups};cache={}
 def evals(p):
  x=p[:-1];key=tuple(x)
  if cache.get('key')==key:return cache['ans']
  E=[];D=[]
  for h in groups:
   A=sum(a*w for a,w in zip(mats[h],x))
   if A.shape[0]==1:l=[A[0,0]];v=np.ones(1)
   else:l,v=eigsh(A,k=1,which='SA',tol=3e-8,v0=starts[h],maxiter=15000,ncv=16);v=v[:,0]
   E.append(l[0]);D.append([float(v@(a@v)) for a in mats[h]])
  ans=(np.array(E),np.array(D));cache.update(key=key,ans=ans);return ans
 def fun(p):return -(p[-1]+density*(4*p[5]+4*p[6]+p[7]))/6
 def jac(p):return -np.r_[np.zeros(5),density*np.array([4,4,1])/6,1/6]
 W=np.zeros((2,9));W[0,:2]=[4,8];W[1,2:5]=[4,4,1]
 cons=[{'type':'eq','fun':lambda p:W@p-[12,48],'jac':lambda p:W},
 {'type':'ineq','fun':lambda p:evals(p)[0]-p[-1],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 if p0 is None:p0=np.r_[[1,1],np.full(3,48/9),np.full(3,1.1),-16.0]
 bounds=[(.05,5)]*2+[(0,20)]*3+[(-5,10)]*3+[(None,None)]
 def cb(p):
  if cb.i%3==0:print(cb.i,fun(p),float(min(evals(p)[0]-p[-1])),list(p),flush=True)
  cb.i+=1
 cb.i=0
 res=minimize(fun,p0,jac=jac,method='SLSQP',bounds=bounds,constraints=cons,callback=cb,options={'maxiter':60,'ftol':1e-8})
 print(res,evals(res.x)[0],flush=True)
 print('weights',list(res.x),flush=True)
 return res
def coefficients():
 q=100000
 p=np.array([172124,63938,238882,572126,1555968,53544,109636,345726],dtype=np.int64)
 assert 4*p[0]+8*p[1]==12*q and 4*p[2]+4*p[3]+p[4]==48*q
 return p,-1453800,q
def reflect_sector(ne,A):
 b=basis(ne);ix={s:i for i,s in enumerate(b)};n=len(b)
 assert n==A.shape[0]
 perms=[[ (2-x)*3+y for x,y in pos],[x*3+2-y for x,y in pos],[y*3+x for x,y in pos]]
 def f(s,p):
  a=[p[i] for i in range(9) if s>>i&1]
  return mask(a),(-1)**sum(a[i]>a[j] for i in range(len(a)) for j in range(i+1,len(a)))
 maps=[];ops=[]
 for p in perms:
  # Cache transform of each 9-bit mask.
  M={a:f(a,p) for a in set(x for pair in b for x in pair)}
  ind=np.array([ix[(M[a][0],M[d][0])] for a,d in b])
  sig=np.array([M[a][1]*M[d][1] for a,d in b],dtype=np.int64)
  R=coo_matrix((sig,(ind,np.arange(n))),shape=A.shape,dtype=np.int64).tocsr()
  assert np.array_equal(ind[ind],np.arange(n)) and np.all(sig*sig[ind]==1)
  assert (R@A-A@R).nnz==0
  maps.append((ind,sig));ops.append(R)
 if ne%2==0:
  ind=np.array([ix[(d,a)] for a,d in b]);sig=np.ones(n,dtype=np.int64)
  R=coo_matrix((sig,(ind,np.arange(n))),shape=A.shape,dtype=np.int64).tocsr()
  assert np.array_equal(ind[ind],np.arange(n)) and (R@A-A@R).nnz==0
  maps.append((ind,sig));ops.append(R)
 X,Y,D=ops[:3]
 assert (X@Y-Y@X).nnz==0 and (D@X@D-Y).nnz==0 and (D@Y@D-X).nnz==0
 if len(ops)==4:assert all((ops[3]@a-a@ops[3]).nnz==0 for a in ops[:3])
 # Compute path group action from selected generators. All group terms
 # are exact signed permutation arrays. For equal ex,ey use D, else not;
 # mixed sectors conjugate by D and certify only ex=-1,ey=1.
 def group(which,parity):
  result=[]
  for bits in product((0,1),repeat=len(which)):
   ind=np.arange(n);sig=np.ones(n,dtype=np.int64);chi=1
   for b0,j,s0 in zip(bits,which,parity):
    if b0:
     ii,ss=maps[j];sig=sig*ss[ind];ind=ii[ind];chi*=s0
   result.append((ind,sig*chi))
  return result
 total=0
 for ex,ey in [(-1,-1),(-1,1),(1,1)]:
  for ed in ((-1,1) if ex==ey else (0,)):
   for ez in ((-1,1) if len(ops)==4 else (0,)):
    which=[0,1];parity=[ex,ey]
    if ed:which.append(2);parity.append(ed)
    if ez:which.append(3);parity.append(ez)
    g=group(which,parity)
    visited=set();r=[];c=[];v=[];ncol=0
    for i in range(n):
     if i in visited:continue
     orb=[int(ind[i]) for ind,sig in g];visited.update(orb);vec=Counter()
     for j,(_,sig) in zip(orb,g):vec[j]+=int(sig[i])
     vec={j:w for j,w in vec.items() if w}
     if not vec:continue
     z=abs(next(iter(vec.values())));assert {abs(w) for w in vec.values()}=={z}
     for k,w in vec.items():r.append(k);c.append(ncol);v.append(w//z)
     ncol+=1
    assert len(visited)==n
    if ncol==0:continue
    V=coo_matrix((v,(r,c)),shape=(n,ncol),dtype=np.int64).tocsr()
    assert all((ops[j]@V-s0*V).nnz==0 for j,s0 in zip(which,parity))
    gram=V.T@V;assert gram.nnz==ncol and np.all(gram.diagonal()>0)
    total+=ncol*(2 if ex!=ey else 1)
    yield (ex,ey,ed,ez),(V.T@A@V).toarray()
 assert total==n,(ne,total,n)
def cert():
 from scipy.sparse import eye
 B=build();p,c,q=coefficients();margins=[]
 for ne,A in sorted(B.items()):
  M=sum(int(k)*a for k,a in zip(p,A))-c*eye(A[0].shape[0],dtype=np.int64,format='csr')
  for sec,M0 in reflect_sector(ne,M):
   assert np.array_equal(M0,M0.T)
   S=2**14
   while int(np.max(np.diag(M0)))*S*S>=2**52:S//=2
   R=np.rint(np.linalg.cholesky(M0.astype(float)-np.eye(len(M0))*500)*S).astype(np.int64)
   # Check squared row sums in small exact int64 chunks to avoid overly
   # conservative large-block max-entry bound.
   rowsum=np.zeros(len(R),dtype=np.int64)
   for k in range(0,len(R),256):
    chunk=R[:,k:k+256]
    assert int(np.max(abs(chunk)))**2*chunk.shape[1]<2**63
    part=np.sum(chunk*chunk,axis=1)
    assert np.max(part)<2**53 and np.max(rowsum)<2**53
    rowsum+=part
   rowmax=int(np.max(rowsum));assert rowmax<2**53
   rr=R.astype(float);Q=rr@rr.T
   assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
   assert int(np.max(abs(M0)))*S**2+rowmax<2**63
   D=M0*S**2-Q.astype(np.int64)
   assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
   margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
   assert margin>0,(ne,sec,len(M0),S,margin)
   margins.append((ne,sec,len(M0),S,rowmax,margin))
   print(margins[-1],flush=True)
 print('nsectors',len(margins),flush=True)
 return (F(c,q)+F(7,8)*F(int(4*p[5]+4*p[6]+p[7]),q))/6
def coverage(L=8,M=8):
 p,c,q=coefficients();E,U=geometry();cov=Counter();uc=Counter();mc=Counter()
 G={tuple(sorted(((x,y),((x+i)%L,(y+j)%M)))) for x,y in product(range(L),range(M)) for i,j in [(1,0),(0,1)]}
 assert len(G)==2*L*M
 for x,y in product(range(L),range(M)):
  sites=[((x+i)%L,(y+j)%M) for i,j in pos];assert len(set(sites))==9
  for i,j,t in E:cov[tuple(sorted((sites[i],sites[j])))]+=int(p[t])
  for i,v in enumerate(sites):uc[v]+=int(p[2+U[i]]);mc[v]+=int(p[5+U[i]])
 assert cov=={k:6*q for k in G}
 assert uc=={v:48*q for v in product(range(L),range(M))}
 assert mc=={v:int(4*p[5]+4*p[6]+p[7]) for v in product(range(L),range(M))}
if __name__=='__main__':
 coverage()
 print(cert())

