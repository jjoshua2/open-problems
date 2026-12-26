import numpy as np
from itertools import product,combinations
from collections import defaultdict
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh,LinearOperator
from scipy.optimize import minimize
import json,time,os
H=152219/50000
R,C=4,5
N=R*C;M=1<<N
P=list(product(range(R),range(C)));idx={p:i for i,p in enumerate(P)}
ps=[tuple(idx[(R-1-x if a else x,C-1-y if b else y)]for x,y in P)for a,b in product([0,1],repeat=2)]
s=np.arange(M,dtype=np.int32);lead=s.copy()
for p in ps:
 t=sum(((s>>i)&1)<<j for i,j in enumerate(p));lead=np.minimum(lead,np.minimum(t,t^(M-1)))
reps,inv,counts=np.unique(lead,return_inverse=True,return_counts=True);dim=len(reps)
def orbit(t):return tuple(sorted({tuple(sorted(p[i]for i in t))for p in ps}))
def anchor(t):
 x0=min(P[i][0]for i in t);y0=min(P[i][1]for i in t);return tuple(sorted((P[i][0]-x0,P[i][1]-y0)for i in t))
def strings(t):return sum(1<<i for i in t)
# operator average after rotating R×C cluster by 90°, total NN couplings need sum =2; keep individually 1.
groups=defaultdict(set)
for n in [2,4]:
 for t in combinations(range(N),n):
  coords=[P[i]for i in t]
  if max(x for x,y in coords)-min(x for x,y in coords)>2 or max(y for x,y in coords)-min(y for x,y in coords)>2:continue
  o=orbit(t);key=min(anchor(k)for k in o);groups[key].add(o)
# Initial trim 4Z to motifs with diameter (2,2) and connected NN or diagonal graph; still many.
terms=[];gdesc=[];base=np.zeros(dim);xbase=[]
def diag(o):
 zz=np.zeros(dim,dtype=np.int8)
 for t in o:
  z=np.ones(dim,dtype=np.int8)
  for i in t:z*=1-2*((reps>>i)&1)
  zz+=z
 return zz.astype(np.float64)/len(o)
for key,oset in sorted(groups.items()):
 os=sorted(oset)
 if len(os)<2 and key not in [((0,0),(0,1)),((0,0),(1,0))]:continue
 if len(key)==4 and not all(any(abs(x-u)+abs(y-v)<=2 for u,v in key if (u,v)!=(x,y))for x,y in key):continue
 dd=[diag(o)for o in os];target=-1. if key in [((0,0),(0,1)),((0,0),(1,0))] else 0.
 base+=target*sum(len(o)*d for o,d in zip(os,dd))/sum(map(len,os))
 for o,d in zip(os[1:],dd[1:]):terms.append(d-dd[0]);gdesc.append((key,os[0],o))
D=np.stack(terms,axis=1);del terms
xgroups=sorted({orbit((i,))for i in range(N)})
# compressed symmetric basis: row reps, block transitions sqrt(count_i/count_j).
X=[]
for o in xgroups:
 ixs=[t[0]for t in o];rr=np.tile(np.arange(dim),len(ixs));cc=np.concatenate([inv[reps^(1<<i)]for i in ixs]);dat=np.sqrt(counts[rr]/counts[cc])/len(ixs);X.append(csr_matrix((dat,(rr,cc)),shape=(dim,dim)))
print('dim',dim,'diag',len(gdesc),'x',len(X),flush=True)
# eigenvector warm
v=np.sqrt(counts).astype(float);v/=np.linalg.norm(v)
ncall=0;best=-1e100;t0=time.time();n=len(gdesc)
def obj(x):
 global v,ncall,best
 # bounded logit free, total transverse coupling exactly h
 z=np.r_[0.,x[n:]];z=np.exp(z-z.max())*np.array([len(o)for o in xgroups]);z=H*z/z.sum()
 d=base+D@x[:n]
 op=LinearOperator((dim,dim),matvec=lambda v:d*v-sum(w*(m@v)for w,m in zip(z,X)),dtype=float)
 e,vec=eigsh(op,k=1,which='SA',v0=v,tol=2e-9,ncv=12,maxiter=1600);v=vec[:,0]
 dgrad=D.T@(v*v);xexpect=np.array([v@(m@v)for m in X]);xgrad=-z*(xexpect-z@xexpect/H)
 E=e[0];ncall+=1
 if E>best:best=E;np.savez('best.npz',x=x,v=v,reps=reps,inv=inv,counts=counts,z=z,base=base,desc=json.dumps(gdesc),xdesc=json.dumps(xgroups),E=E);print(ncall,E,'t',time.time()-t0,flush=True)
 return -E,-np.r_[dgrad,xgrad[1:]]
x=np.zeros(n+len(X)-1)
if __import__("os").path.exists('best.npz'):x=np.load('best.npz')['x']
r=minimize(obj,x,jac=True,method='L-BFGS-B',bounds=[(-1.,1.)]*n+[(-5,5)]*(len(X)-1),options=dict(maxiter=90,ftol=1e-11,gtol=1e-7,maxcor=12))
print(r.message,r.fun,flush=True)
