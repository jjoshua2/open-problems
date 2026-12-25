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
w=json.load(sys.stdin);w['X']=w['Y']=4
V=F(w['V']);W=F(w.get('W',0));q,Q,alpha=(w[k]for k in ('q','Q','alpha'));assert 0<=alpha<=q and Q==24
def coverage(w):
 C=Counter()
 for tx,ty,rot in product(range(L),range(L),range(2)):
  def phys(i):
   x,y=i%4,i//4
   if rot:x,y=y,x
   return ((ty+y)%L)*L+(tx+x)%L
  assert len({phys(i)for i in range(16)})==16
  for kind,h,z,c in w['coeff']:
   assert len(set(h+z))==len(h)+len(z)
   assert len(z)%2==0
   if kind=='K':
    assert len(h)==2 and abs(h[0]%4-h[1]%4)+abs(h[0]//4-h[1]//4)==1
   else:assert kind=='Z' and not h and len(z)in (2,4)
   C[kind,tuple(sorted(map(phys,h))),tuple(sorted(map(phys,z)))]+=c
 ed={tuple(sorted((i,((i//L+dy)%L)*L+(i%L+dx)%L)))for i in range(S)for dx,dy in [(1,0),(0,1)]}
 target={('K',e,()):4*Q*alpha for e in ed};target.update({('Z',(),e):Q*(V-W)*q for e in ed})
 diag={tuple(sorted((i,((i//L+dy)%L)*L+(i%L+dx)%L)))for i in range(S)for dx,dy in [(1,1),(1,-1)]}
 plaquettes={tuple(sorted(((y+dy)%L)*L+(x+dx)%L for dx,dy in product(range(2),repeat=2)))for y,x in product(range(L),repeat=2)}
 assert len(ed)==len(diag)==2*S and len(plaquettes)==S
 target.update({('Z',(),e):Q*W*q/2 for e in diag});target.update({('Z',(),z):Q*W*q/2 for z in plaquettes})
 assert {k:v for k,v in C.items()if v}=={k:v for k,v in target.items()if v}
 print('coverage exact',len(C),'128 bonds pass',flush=True)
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
def gram_residual(A,buffer):
 # Generate a candidate integer Gram with a positive diagonal reserve; exact arithmetic
 # verifies the decomposition, even if the Cholesky proposal itself is imperfect.
 assert np.array_equal(A,A.T) and A.dtype==np.int64
 S=2**14
 maxdiag=int(np.max(np.diag(A)));assert maxdiag>0
 while maxdiag*S*S>=2**52 and S>1:S//=2
 assert maxdiag*S*S<2**53
 raw=np.rint(np.linalg.cholesky(A.astype(float)-np.eye(len(A))*buffer)*S)
 assert np.all(np.isfinite(raw)) and np.max(abs(raw))<2**31
 R=raw.astype(np.int64)
 sums=np.zeros(len(R),dtype=np.int64)
 for k in range(0,len(R),256):
  x=R[:,k:k+256];assert int(np.max(abs(x)))**2*x.shape[1]<2**63
  v=np.sum(x*x,axis=1);assert int(v.max())<2**53 and int(sums.max())<2**53
  sums+=v
 rowmax=int(sums.max());assert rowmax<2**53
 Q=R.astype(float)@R.astype(float).T
 assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
 assert int(np.max(abs(A)))*S*S+rowmax<2**63
 D=A*S*S-Q.astype(np.int64)
 assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
 m=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
 return D,dict(scale=S,rowmax=rowmax,buffer=buffer,margin=m)

def verify(A):
 # A failed first-level diagonal-dominance test does not establish non-PSD.
 # If needed, certify the exact residual by a second Gram and exact positive
 # diagonal dominance: A*S1²=R1R1^T+D1, D1*S2²=R2R2^T+D2.
 # All candidate choices untrusted; no result accepted without strict final DD.
 for buffer in (500,1000,1500,2000,2200):
  try:D,first=gram_residual(A,buffer)
  except (AssertionError,np.linalg.LinAlgError):continue
  if first['margin']>0:return [first]
  diagonal=int(np.min(np.diag(D)))
  if diagonal<=0:continue
  for b2 in sorted(set(max(1,diagonal//k) for k in (8,16,32,64)),reverse=True):
   try:D2,second=gram_residual(D,b2)
   except (AssertionError,np.linalg.LinAlgError):continue
   if second['margin']>0:return [first,second]
 raise RuntimeError('no exact PSD proof found for candidate block')

def exact_psd(C,lens,b):
 A=C.toarray();n=len(lens);assert abs(b)*int(max(lens))<2**62
 A[np.diag_indices(n)]-=b*lens
 levels=verify(A)
 return levels[-1]['margin']
coverage(w); start=time.monotonic();B=[];mins=[];fixed=w.get('B')
for n in range(9):
 A,st,loc=hamiltonian(w,n);ok=[];margin=[]
 for C,lens in blocks(w,A,st,loc):
  if fixed is None:
   S0=diags(1/np.sqrt(lens));m=S0@C@S0;lev=float(m[0,0])if len(lens)==1 else eigsh(m,k=1,which='SA',tol=1e-10,return_eigenvectors=False)[0]
   b=floor(lev)-2000
  else:b=fixed[n]
  try:val=exact_psd(C,lens,b)
  except (AssertionError,np.linalg.LinAlgError):
   assert fixed is None;b-=5000;val=exact_psd(C,lens,b)
  ok.append(b);margin.append(val)
 B.append(min(ok));mins+=margin
 print('sector',n,'b',B[-1],'blocks',len(ok),'minmargin',min(margin),flush=True)
# use stronger exact free lower already proven in previous Fourier CI/sign packet
K=-F(791053391,10**9)
e=F(min(B),2*q*Q)+(1-F(alpha,q))*K+V/2+W/8
print('CERTIFIED',json.dumps({'V':str(V),'W':str(W),'B':B,'minimum_margin':min(mins),'site_lower':str(e),'float':float(e),'seconds':time.monotonic()-start,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}),flush=True)
