import json,sys,base64,struct
from fractions import Fraction as F
from math import lcm,isqrt
from itertools import combinations,product
from functools import lru_cache
from bisect import bisect_left
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import cholesky
import time
t0=time.perf_counter()
d=json.loads(sys.argv[1]);V=d["seed"]["V"];N=64
raw=base64.b64decode(d["packed"]);pos=0;masks=[];coeff=[];base=(1<<32)-1
while pos<len(raw):
 n=raw[pos];ids=raw[pos+1:pos+1+n];z=struct.unpack_from("<i",raw,pos+1+n)[0];pos+=1+n+4
 assert len(ids)==n and len(set(ids))==n and all(i<64 for i in ids)
 s=base
 for i in ids:s^=1<<i
 assert s.bit_count()==32;masks.append(s);coeff.append(z)
assert masks[0]==base and pos==len(raw) and len(masks)==d["count"] and len(set(masks))==len(masks)
def plus(x,y):return (x[0]+y[0],x[1]+y[1])
def scale(x,n):return (x[0]*n,x[1]*n)
def sub(x,y):return (x[0]-y[0],x[1]-y[1])
def times(x,y):return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
Z=(0,0)
def sumz(xs):
 a=b=0
 for u,v in xs:a+=u;b+=v
 return a,b
C2=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]
xy=list(product(range(8),repeat=2))
def lam(p,q):
 a,b=xy[p];c,d=xy[q];return plus(C2[(a-c)%8],C2[(b-d)%8])
eps=[scale(plus(C2[i],C2[j]),-1)for i,j in xy]
Psum=[[((i+a)%8,(j+b)%8)for a,b in xy]for i,j in xy]
orbit=[];vir=[];D0=1;seen=set()
for o in d['seed']['orbital']:
 x,y=o['k'];k=8*x+y;q=8*((x+4)%8)+(y+4)%8
 assert k not in seen and q not in seen;seen.update([k,q])
 if o['r'] is None:a=b=(F(0),F(1,2));assert eps[k]==Z
 else:
  r=F(round(F(o['r'])*10000),10000);a=(F(1-r*r,1+r*r),F(0));b=(F(2*r,1+r*r),F(0));assert plus(times(a,a),times(b,b))==(1,0)
 orbit.append(((k,a),(q,b)));vir.append(((k,scale(b,-1)),(q,a)))
 for u in a+b:D0=lcm(D0,u.denominator)
assert len(seen)==64 and len(orbit)==32
O=[[(k,tuple(int(t*D0)for t in u))for k,u in r]for r in orbit+vir]
D=64*D0**4
@lru_cache(None)
def K(a,b):
 return scale(sumz(times(times(u,v),eps[k])for k,u in O[a]for l,v in O[b]if k==l),64*D0**2)
# Alternate direct antisymmetrized unsorted orbital four-component sum; no wedge map used.
@lru_cache(None)
def pair(a,b,c,d):
 assert a<b and c<d
 acc=Z
 for p,x in O[a]:
  for q,y in O[b]:
   for r,z in O[c]:
    for s,w in O[d]:
     if Psum[p][q]!=Psum[r][s]:continue
     v=sub(lam(p,r),lam(p,s))
     acc=plus(acc,times(times(times(x,y),times(z,w)),v))
 return scale(acc,V)
def A(a,b,c,d):
 if a==b or c==d:return Z
 return scale(pair(*sorted((a,b)),*sorted((c,d))), (1 if a<b else -1)*(1 if c<d else -1))
def occ(w):
 ans=[]
 while w:
  l=w&-w;ans.append(l.bit_length()-1);w^=l
 return ans
def sign(t,rem,add):
 # explicit sorted occupation list remove/insert, not bit parity of intermediate masks
 a=occ(t);s=1
 for i in rem:
  k=bisect_left(a,i);assert a[k]==i;s*=(-1)**k;a.pop(k)
 for i in reversed(add):
  k=bisect_left(a,i);assert k==len(a)or a[k]!=i;s*=(-1)**k;a.insert(k,i)
 return s,sum(1<<i for i in a)
def diag(s):
 a=occ(s);return plus(sumz(K(i,i)for i in a),sumz(pair(i,j,i,j)for i,j in combinations(a,2)))
def elem(s,t):
 rr=occ(t&~s);aa=occ(s&~t);sg,w=sign(t,rr,aa);assert w==s
 if len(rr)==1:
  a=aa[0];c=rr[0];return scale(plus(K(a,c),sumz(A(a,j,c,j)for j in occ(s&t))),sg)
 assert len(rr)==2
 return scale(pair(*aa,*rr),sg)
# Exact integer element interval converted independently to IEEE float, verify exact absolute error < 10^-12.
S=10**60;sqrtlo=F(isqrt(2*S*S),S);sqrthi=sqrtlo+F(1,S);assert sqrtlo**2<2<sqrthi**2
def asfloat(q):
 a,b=q;lo,hi=sorted([F(a,D)+F(b,D)*sqrtlo,F(a,D)+F(b,D)*sqrthi]);f=float((lo+hi)/2);v=F(f)
 assert max(abs(v-lo),abs(v-hi))<F(1,10**12)
 return f
n=len(masks);norm=sum(z*z for z in coeff);tot=Z;ri=[];ci=[];vs=[];pairs=0;nz=0
for i,s in enumerate(masks):
 q=diag(s);tot=plus(tot,scale(q,coeff[i]**2))
 if q!=Z:ri.append(i);ci.append(i);vs.append(asfloat(q))
 for j in range(i):
  t=masks[j]
  if (s^t).bit_count()>4:continue
  q=elem(s,t);pairs+=1
  if q!=Z:
   nz+=1;tot=plus(tot,scale(q,2*coeff[i]*coeff[j]))
   f=asfloat(q);ri.extend([i,j]);ci.extend([j,i]);vs.extend([f,f])
aa,bb=tot;lo,hi=sorted([F(aa,D*norm*N)+F(bb,D*norm*N)*sqrtlo,F(aa,D*norm*N)+F(bb,D*norm*N)*sqrthi]);U=F(-((-hi*10**11).numerator//(-hi*10**11).denominator),10**11)
row=dict(V=V,basis=n,pairs=pairs,nonzero_offdiag=nz,den_O=str(D0),norm=str(norm),a=str(aa),b=str(bb),D=str(D),U=str(U))
print("INDEPENDENT",json.dumps(row),flush=True)
print("arithmetic seconds",time.perf_counter()-t0,flush=True)
if len(sys.argv)<3 or sys.argv[2]!="solve":exit(0)
H=csr_matrix((vs,(ri,ci)),shape=(n,n));assert H.nnz==len(vs);mxdeg=int(np.max(np.diff(H.indptr)));print("sparse degree",mxdeg,"nnz",H.nnz,flush=True)
del ri,ci,vs
v0=np.array(coeff,float);v0/=np.linalg.norm(v0)
vals,vec=eigsh(H,k=2,which='SA',v0=v0,tol=1e-13,ncv=20)
order=np.argsort(vals);vals=vals[order];vec=vec[:,order]
res=[np.linalg.norm(H@vec[:,i]-vals[i]*vec[:,i])for i in range(2)]
print("numerical eigenvalues",vals.tolist(),"residuals",res,"gap",float(vals[1]-vals[0]),flush=True)
# Independent rigorous lower via shifted Cholesky PSD proposal and directed residual bound.
lam=float(vals[0]-1e-8)
A=H.toarray(order='F');old=A.diagonal().copy();A[np.diag_indices(n)]-=lam
assert all(abs(F(float(v))-F(float(w))+F(lam))<F(1,10**12)for v,w in zip(A.diagonal(),old))
L=cholesky(A,lower=True,overwrite_a=False,check_finite=False)
print("shifted Cholesky",lam,"factor max",float(np.max(np.abs(L))),flush=True)
# IEEE binary64 dot bound conservatively uses 2n+4 rounding operations, and absolute underflow reserve.
g=F(2*n+4,2**53-(2*n+4))
assert np.all(np.isfinite(L)) and np.max(np.abs(L))<100
# Exact row sum of |L|*|L|^T bounded with two positive reductions and gamma bound.
absL=np.abs(L);colsum=np.sum(absL,axis=0);prodmax=float(np.max(absL@colsum));del absL
absp=F(prodmax)/(1-g)**2+F(1,10**100)
rmax=0.
for i in range(0,n,128):
 R=A[i:i+128,:]-L[i:i+128,:]@L.T
 rmax=max(rmax,float(np.max(np.sum(np.abs(R),axis=1))))
assert np.isfinite(rmax)
# subtraction and sum of nonnegative magnitudes relative bound with subnormal reserve
obs=F(rmax)/(1-g)+F(1,10**100)
input_err=F(mxdeg+1,10**12)
err=g*absp+obs+input_err+F(1,10**100)
lower=F(lam)-err;upper=U*N
assert lower<upper and upper-lower<F(1,10**5)
print("RIGOROUS",json.dumps(dict(shift=str(F(lam)),gamma=str(g),absprod_upper=str(absp),observed_rmax=rmax,obs_upper=str(obs),input_error=str(input_err),error=str(err),lower=str(lower),upper=str(upper),float=[float(lower),float(upper),float(upper-lower)],seconds=time.perf_counter()-t0)),flush=True)
