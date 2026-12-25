import numpy as np,itertools,json,sys,gzip,base64,hashlib
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from fractions import Fraction as F
from math import ceil
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
base=sorted([(0,-1,1),(0,0,0),(0,0,5),(1,-1,2),(1,-1,3),(1,0,4)])
def nb(v):
 x,y,i=v;out={(x,y,(i+1)%6),(x,y,(i-1)%6)}
 for k in(i,(i-1)%6):
  dx,dy=D[k];out|={(x+dx,y+dy,(k+3)%6),(x+dx,y+dy,(k+4)%6)}
 return out
sx,sy=int(sys.argv[2]),int(sys.argv[3]);cells=[(0,0),(sx,0),(0,sy)];sites=[(x+u,y+v,i)for u,v in cells for x,y,i in base];assert len(set(sites))==18
E=[(i,j)for i,v in enumerate(sites)for j,w in enumerate(sites)if i<j and w in nb(v)];assert len(E)==38
dim=int(sys.argv[1]);assert dim==2;n=18;N=dim**n;idx=np.arange(N,dtype=np.int64);powr=np.array([dim**k for k in range(n)],np.int64)
digits=(idx[:,None]//powr[None,:])%dim;m=digits.sum(1)==n*(dim-1)//2;states=idx[m];dig=digits[m];ix=np.full(N,-1,np.int64);ix[states]=np.arange(len(states));del digits,idx
r=np.arange(len(states));diag=np.zeros(len(states),np.int64);rows=[];cols=[];v=[];trans=[]
for i,j in E:
 a,b=dig[:,i],dig[:,j];diag+=(2*a-1)*(2*b-1)if dim==2 else(a-1)*(b-1)
 for dd in(-1,1):
  mask=(a+dd>=0)&(a+dd<dim)&(b-dd>=0)&(b-dd<dim);s=r[mask];t=ix[states[mask]+dd*(powr[i]-powr[j])];assert np.all(t>=0);trans.append((s,t));rows.append(t);cols.append(s);v.append(np.full(len(s),2 if dim==2 else 1,np.int8))
rows.append(r);cols.append(r);v.append(diag);H=coo_matrix((np.concatenate(v),(np.concatenate(rows),np.concatenate(cols))),shape=(len(r),len(r))).tocsr();assert (H!=H.T).nnz==0
# deterministic nonzero random start, even under spin flip if both sectors? use generic and symmetrize afterwards.
rng=np.random.default_rng(20261225);e,V=eigsh(H.astype(float),k=1,which='SA',v0=rng.normal(size=len(r)),tol=1e-10,maxiter=2000)
v=V[:,0];par=1 if v@v[::-1]>=0 else -1;v=v+par*v[::-1];v/=np.linalg.norm(v);q=np.rint(v*2**30).astype(np.int32)
for i in range(len(q)//2):q[-1-i]=par*q[i]
if len(q)%2 and par<0:q[len(q)//2]=0
assert np.array_equal(q[::-1],par*q)
z=list(map(int,q));norm=sum(a*a for a in z);num=sum(int(diag[i])*a*a for i,a in enumerate(z));fac=2 if dim==2 else 1
for s,t in trans:num+=fac*sum(z[int(i)]*z[int(j)]for i,j in zip(s,t))
ratio=F(num,norm*n*(4 if dim==2 else 1));upper=F(ceil(ratio*10**9),10**9)
print('RESULT',dim,len(q),'par',par,'numeric',float(e[0]/n/(4 if dim==2 else 1)),'exact',str(ratio),'upper',str(upper),'norm',norm,'num',num,flush=True)
raw=q.astype('<i4').tobytes();print('WITNESS',json.dumps(dict(dim=dim,cells=cells,sites=sites,bonds=E,parity=par,count=len(q),sha256=hashlib.sha256(raw).hexdigest(),data=base64.b64encode(gzip.compress(q[:(len(q)+1)//2].astype('<i4').tobytes(),mtime=0)).decode(),encoding='gzip-half-i4-flip',norm=str(norm),num=str(num),raw=str(ratio),upper=str(upper)),separators=(',',':')),flush=True)
