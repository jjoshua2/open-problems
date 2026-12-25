from fractions import Fraction as F
from collections import Counter
from itertools import product,combinations
from math import floor
import sys,json,resource,time
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.linalg import cholesky
S=64;L=8
def hamiltonian(w,n):
 states=[sum(1<<i for i in p)for p in combinations(range(16),n)]
 st=np.array(states,dtype=np.int64);loc={s:i for i,s in enumerate(states)}
 z=np.array([2*((st>>i)&1)-1 for i in range(16)],dtype=np.int64)
 dd=np.zeros(len(st),dtype=np.int64);rr=[];cc=[];vv=[]
 # exact integer sums bounded by total abs coefficient
 assert sum(abs(c)for k,h,zr,c in w['coeff'])<2**50
 for kind,h,zr,v in w['coeff']:
  d=np.prod(z[zr],axis=0)if zr else np.ones(len(st),np.int64)
  if kind=='Z':dd+=v*d;continue
  i,j=h
  for c in np.flatnonzero(((st>>i)^(st>>j))&1):
   s=states[c];a,b=(i,j)if s>>j&1 else(j,i)
   sign=(-1)**((s&((1<<b)-1)).bit_count());s^=1<<b
   sign*=(-1)**((s&((1<<a)-1)).bit_count());s|=1<<a
   rr.append(loc[s]);cc.append(c);vv.append(-v*sign*int(d[c]))
 A=coo_matrix((np.array(vv+list(dd),np.int64),(rr+list(range(len(st))),cc+list(range(len(st))))),shape=(len(st),)*2).tocsr()
 A.eliminate_zeros();assert (A-A.T).nnz==0
 return A,states,loc
def signed_map(states,loc,perm):
 out=[];sg=[]
 for s in states:
  p=[perm[i] for i in range(len(perm)) if s>>i&1];t=sum(1<<i for i in p);out.append(loc[t]);sg.append((-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p))))
 return np.array(out),np.array(sg,dtype=np.int64)
def blocks(w,A,states,loc):
 X,Y=w['X'],w['Y'];M=X*Y;d=len(states)
 maps=[signed_map(states,loc,[(i//X if not fy else Y-1-i//X)*X+(i%X if not fx else X-1-i%X) for i in range(M)]) for fy,fx in product(range(2),repeat=2)]
 # Verify on full signed Fock space that these are commuting, involutive
 # permutation symmetries of actual integer matrix (not merely orbit sums).
 one=np.arange(d);m1,s1=maps[1];m2,s2=maps[2];m3,s3=maps[3]
 assert np.array_equal(m1[m2],m3) and np.array_equal(s2*s1[m2],s3)
 assert np.array_equal(m2[m1],m3) and np.array_equal(s1*s2[m1],s3)
 for m,s in maps:
  assert np.array_equal(m[m],one) and np.all(s*s[m]==1)
  D=diags(s,format='csr',dtype=np.int64);assert (D@A[m,:][:,m]@D-A).nnz==0
 total=0
 for cy,cx in product((-1,1),repeat=2):
  chars=[1,cx,cy,cx*cy];visited=set();rr=[];cc=[];vv=[];lens=[]
  for i in range(d):
   if i in visited:continue
   orbit={};valid=True
   for (m,s),c in zip(maps,chars):
    j=int(m[i]);v=int(s[i])*c
    if j in orbit and orbit[j]!=v:valid=False
    orbit[j]=v
   visited.update(orbit)
   if not valid:continue
   for j,v in orbit.items():rr.append(j);cc.append(len(lens));vv.append(v)
   lens.append(len(orbit))
  if not lens:continue
  total+=len(lens);P=coo_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(d,len(lens))).tocsr()
  assert (P.T@P-diags(lens,dtype=np.int64)).nnz==0
  C=(P.T@A@P).tocsr();yield C,np.array(lens,dtype=np.int64)
 assert total==d
def exact_psd(C,lens,b):
 # M is an integer matrix. Cholesky only supplies integer Gram candidate.
 # Reserve eigenvalue safety margin through chosen b and strict diagonal dominance.
 n=len(lens);A=C.toarray();A[np.diag_indices(n)]-=b*lens
 scale=10000
 norm0=int(np.max(abs(A)));scale=min(scale,int(np.sqrt((2**51-1)/max(norm0,1)))); assert norm0*scale**2<2**52
 R=np.rint(cholesky(A.astype(float)-1000*np.eye(n),lower=True,check_finite=False)*scale).astype(np.int64)
 maxr=int(abs(R).max());assert maxr**2<2**53
 sums=np.zeros(n,dtype=np.int64)
 for j in range(0,n,128):
  rj=R[:,j:j+128];assert maxr**2*128<2**62
  sums+=np.sum(rj*rj,axis=1,dtype=np.int64);assert int(sums.max())<2**53
 norm=int(sums.max())
 # exact double GEMM: every partial sum of products <= max squared row norm
 # by Cauchy-Schwarz, each product and partial sum integral and <2**53.
 r=R.astype(float);G=(r@r.T).astype(np.int64);D=A*scale**2-G
 assert np.array_equal(D,D.T)
 assert int(abs(D).max())*n<2**62
 margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1,dtype=np.int64)))
 assert margin>0,(n,b,margin)
 return margin


def shifted(w,V,W):
 q=w['q']*3;co=Counter()
 for k,h,z,v in w['coeff']:co[k,tuple(h),tuple(z)]+=3*v
 for i,j in combinations(range(16),2):
  dx,dy=abs(i%4-j%4),abs(i//4-j//4)
  if dx+dy==1:co['Z',(),(i,j)]+=(V-4)*q
  if dx==dy==1:co['Z',(),(i,j)]+=4*W*q/3
 assert all(F(v).denominator==1 for v in co.values())
 return dict(V=str(V),W=str(W),q=q,alpha=w['alpha']*3,Q=24,coeff=[[k,list(h),list(z),int(v)]for (k,h,z),v in sorted(co.items())if v],X=4,Y=4)

if __name__=='__main__':
 w=json.load(sys.stdin);K=F(-791053391,10**9);A=[];nnd=[];pc=[]
 for n in range(9):
  M,st,loc=hamiltonian(w,n);st=np.array(st,dtype=np.int64);z=np.array([2*((st>>i)&1)-1 for i in range(16)])
  A.append(M.astype(float)/(4*w['q']))
  nnd.append(diags(sum(z[i]*z[j]for i,j in combinations(range(16),2)if abs(i%4-j%4)+abs(i//4-j//4)==1)/4))
  B=np.zeros(len(st),np.int64)
  for y,x in product(range(3),repeat=2):
   i=x+4*y;j=i+1;k=i+4;l=i+5
   B+=(z[i]==-z[j])&(z[i]==-z[k])&(z[i]==z[l])
  pc.append(diags(B*4/3))
 for V,W in [(4,F(1,8)),(4,F(1,4)),(4,F(1,2)),(4,1),(4,-F(1,4)),(4,-F(1,2)),(4,-1),(5,F(1,4)),(5,F(1,2)),(6,1),(3,-F(1,2)),(3,-1)]:
  e=[]
  for n,(M,X,Y)in enumerate(zip(A,nnd,pc)):
   H=M+float(V-4)*X+float(W)*Y;dv=float(H[0,0])if H.shape[0]==1 else eigsh(H,k=1,which='SA',tol=1e-8,return_eigenvectors=False,ncv=24)[0];e.append(dv)
  val=2*min(e)/24+(1-w['alpha']/w['q'])*float(K)+float(V)/2
  print('checker-screen',str(V),str(W),val,'n',np.argmin(e),flush=True)
