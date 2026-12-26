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
V,q,Q=(w[k]for k in ('V','q','Q'));assert V==1 and q==100000 and Q==24
TYPES=[(0,1),(0,3),(1,2),(2,3)]
def dtype(a,b,L):
 dx=abs(a%L-b%L);dy=abs(a//L-b//L)
 if L==8:dx=min(dx,L-dx);dy=min(dy,L-dy)
 return tuple(sorted((dx,dy)))
def coverage(w):
 C=Counter()
 for tx,ty,rot in product(range(L),range(L),range(2)):
  def phys(i):
   x,y=i%4,i//4
   if rot:x,y=y,x
   return ((ty+y)%L)*L+(tx+x)%L
  assert len({phys(i)for i in range(16)})==16
  for kind,h,z,c in w['coeff']:
   assert len(set(h+z))==len(h)+len(z) and all(0<=i<16 for i in h+z) and type(c) is int
   assert len(z)%2==0
   if kind=='KK':
    assert len(h)==len(z)==2 and dtype(*h,4)==dtype(*z,4)==(0,1)
    a,b=sorted([tuple(sorted(map(phys,h))),tuple(sorted(map(phys,z)))])
    C[kind,a,b]+=c
   else:
    if kind=='K':assert len(h)==2 and dtype(*h,4) in TYPES and (not z or (dtype(*h,4)==(0,1) and len(z)==2))
    else:assert kind=='Z' and not h and len(z)in (2,4)
    C[kind,tuple(sorted(map(phys,h))),tuple(sorted(map(phys,z)))]+=c
 target={}
 coeff=[]
 for typ in TYPES:
  ed={e for e in combinations(range(S),2) if dtype(*e,8)==typ}
  mult=1 if typ[0]==0 else 2
  assert len(ed)==128*mult
  local=sum(c for kind,h,z,c in w['coeff'] if kind=='K' and not z and dtype(*h,4)==typ)
  k=F(local,mult)
  assert k.denominator==1
  target.update({('K',e,()):k for e in ed});coeff.append(k/(4*q*Q))
  if typ==(0,1):target.update({('Z',(),e):Q*V*q for e in ed})
 assert {k:v for k,v in C.items()if v}=={k:v for k,v in target.items()if v}
 print('coverage exact',len(C),'long global coeff',list(map(str,coeff)),flush=True)
 return coeff
def free_lower(coeff):
 rem=[F(1)-coeff[0],*(-x for x in coeff[1:])]
 s0=F(1414213562373095,10**15);s1=F(1414213562373096,10**15);assert s0*s0<2<s1*s1
 cos=[(F(1),F(0)),(F(0),F(1,2)),(F(0),F(0)),(F(0),F(-1,2)),(F(-1),F(0)),(F(0),F(-1,2)),(F(0),F(0)),(F(0),F(1,2))]
 vals=[]
 for x,y in product(range(8),repeat=2):
  a=b=F(0)
  for t,c in zip(TYPES,rem):
   shifts={(sx*i,sy*j)for i,j in {t,t[::-1]}for sx in (-1,1)for sy in (-1,1)}
   for i,j in shifts:
    u,v=cos[(x*i+y*j)%8];a-=c*u;b-=c*v
  vals.append(a+b*(s0 if b>=0 else s1))
 assert sum(vals)<=0
 return sum(sorted(vals)[:32],F(0))/64
def hamiltonian(w,n):
 states=[sum(1<<i for i in p)for p in combinations(range(16),n)]
 st=np.array(states,dtype=np.int64);loc={s:i for i,s in enumerate(states)}
 z=np.array([2*((st>>i)&1)-1 for i in range(16)],dtype=np.int64)
 dd=np.zeros(len(st),dtype=np.int64);rr=[];cc=[];vv=[]
 # exact integer sums bounded by total abs coefficient
 assert sum(abs(c)for k,h,zr,c in w['coeff'])<2**50
 for kind,h,zr,v in w['coeff']:
  if kind=='KK':
   i,j=h;u,t=zr
   for c in np.flatnonzero((((st>>i)^(st>>j))&1)&(((st>>u)^(st>>t))&1)):
    s=states[c];sign=1
    for a,b in ((i,j),(u,t)):
     if s>>a&1:a,b=b,a
     assert s>>b&1 and not(s>>a&1)
     sign*=(-1)**((s&((1<<b)-1)).bit_count());s^=1<<b
     sign*=(-1)**((s&((1<<a)-1)).bit_count());s|=1<<a
    rr.append(loc[s]);cc.append(c);vv.append(v*sign)
   continue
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

coeff=coverage(w); start=time.monotonic();B=[];mins=[];fixed=w.get('B')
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
K=free_lower(coeff)
e=F(min(B),2*q*Q)+K+F(V,2)
print('FREE',str(K),float(K),flush=True)
print('CERTIFIED',json.dumps({'V':V,'B':B,'minimum_margin':min(mins),'site_lower':str(e),'float':float(e),'seconds':time.monotonic()-start,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}),flush=True)
