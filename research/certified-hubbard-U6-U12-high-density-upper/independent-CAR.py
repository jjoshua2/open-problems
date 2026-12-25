import numpy as np,json,hashlib,sys,time,resource,math
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from scipy.sparse import csr_matrix
P=Path(sys.argv[1]);record=json.loads((P/sys.argv[2]).read_text())
U,X,Y=record['U'],record['nx'],record['ny'];N=X*Y;assert N==12 and X==3 and Y==4
MASK=(1<<N)-1
pc=np.array([i.bit_count()for i in range(1<<(N+1))],dtype=np.int8)
@lru_cache(None)
def bits(n):return np.flatnonzero(pc[:1<<N]==n).astype(np.int64)
@lru_cache(None)
def indices(n):
 v=np.full(1<<N,-1,np.int64);v[bits(n)]=np.arange(len(bits(n)),dtype=np.int64);return v
def act(z,j,create):
 if create==bool((z>>j)&1):return None
 return z^(1<<j),(-1)**((z&((1<<j)-1)).bit_count())
# Independently list bonds via unordered coordinate pairs.
sites=list(__import__('itertools').product(range(X),range(Y)))
edges=[(i,j)for i,a in enumerate(sites)for j,b in enumerate(sites)if i<j and sum(abs(x-y)for x,y in zip(a,b))==1]
assert len(edges)==17
@lru_cache(None)
def hop(k):
 b=bits(k);ix=indices(k);rows=[];cols=[];val=[]
 for col,x in enumerate(b):
  for a,c in edges:
   for i,j in ((a,c),(c,a)):
    h=act(int(x),i,False)
    if h is not None:
     z,s=h;h=act(z,j,True)
     if h is not None:
      z,t=h;rows.append(ix[z]);cols.append(col);val.append(-s*t)
 H=csr_matrix((np.array(val,dtype=np.int64),(rows,cols)),shape=(len(b),len(b)))
 assert (H!=H.T).nnz==0
 return H
@lru_cache(None)
def dvec(s):return pc[bits(s[0])[:,None]&bits(s[1])[None,:]].astype(np.int64)
def apply(s,a,Donly=False):
 D=dvec(s);A,B=hop(s[0]),hop(s[1]);out=[]
 assert np.max(abs(a))*((U+4)*N)<2**62
 for v in a:
  z=v.reshape(D.shape);w=D*z
  if not Donly:w=U*w+A@z+(B@z.T).T
  out.append(w.ravel())
 return np.array(out)
@lru_cache(8)
def moving(s,k,add):
 # local mode order up0,...up11,down0,...down11. Build full packed bit vector and direct parity.
 sp,i=divmod(k,N);u,d=s;x=bits(u);y=bits(d);xx=x[:,None]|(y[None,:]<<N);xx=xx.ravel()
 t=list(s);t[sp]+=1 if add else -1;t=tuple(t)
 if not 0<=t[sp]<=N:return t,None,None,None
 source=np.flatnonzero(((xx>>k)&1)==int(not add));old=xx[source];new=old^(1<<k)
 # split low/high 12 bits for popcount of occupied modes preceding k.
 prior=old&((1<<k)-1);sign=1-2*((pc[prior&MASK]+pc[prior>>N])&1)
 dest=indices(t[0])[new&MASK]*len(bits(t[1]))+indices(t[1])[new>>N]
 assert np.all(dest>=0) and len(np.unique(dest))==len(dest)
 return t,source,dest,sign.astype(np.int64)
def change(s,a,k,add):
 t,i,j,z=moving(s,k,add)
 if i is None:return t,None
 out=np.zeros(a.shape[:-1]+(len(bits(t[0]))*len(bits(t[1])),),dtype=np.int64);out[...,j]=a[...,i]*z
 return t,out
def read(s):
 filename=f'q_{U}_{X}_{Y}_{s[0]}_{s[1]}_small.npy';q=np.load(P/filename,allow_pickle=False);m=json.loads((P/'q_manifest.json').read_text())
 assert q.dtype==np.int16 and hashlib.sha256(q.astype('<i2').tobytes()).hexdigest()==m[filename]
 return q.astype(np.int64)
a0,b0=tuple(record['sa']),tuple(record['sb']);A0,B0=read(a0),read(b0)
rs=[(a0,b0,A0,B0,())]
# transfer operator list numbering reconstructed from ordered seam edges and both spin channels.
ops=[(i+sp*N,j+sp*N,d)for i,j in [((X-1)*Y+k,k)for k in range(Y)]for sp in (0,1)for d in (-1,1)]
assert len(ops)==16
for z,(i,j,d)in enumerate(ops):
 s,a=change(a0,A0,i,d==1);t,b=change(b0,B0,j,d==-1)
 if a is not None and b is not None and np.any(a)and np.any(b):rs.append((s,t,a,b,(z,)))
assert record['mode']=='relax'
for s,t,a,b,p in rs[1:].copy():
 rs.append((s,t,apply(s,a[None,:])[0],b,p+(0,)));rs.append((s,t,a,apply(t,b[None,:])[0],p+(1,)))
assert [list(r[-1])for r in rs]==record['paths'] and len(rs)==49
coeff=record['q'];assert all(type(c)==int for c in coeff)
g=defaultdict(list);total=tuple(x+y for x,y in zip(a0,b0))
for k,(s,t,a,b,p)in enumerate(rs):
 assert tuple(x+y for x,y in zip(s,t))==total
 g[s,t].append(k)
coll={};maxdot=0
def dot(a,b):
 global maxdot
 # All current vectors satisfy exact int64 square sum, use actual row norm to guard binary64.
 for z in (a,b):assert int(np.abs(z).max())**2*z.shape[1]<2**63
 bound=math.isqrt(int((a*a).sum(1).max())*int((b*b).sum(1).max()))
 assert bound<2**53;maxdot=max(maxdot,bound)
 d=a.astype(float)@b.astype(float).T;assert np.all(d==np.rint(d));return d.astype(np.int64)
def sums(k,l,x,y):
 return sum(coeff[i]*coeff[j]*int(x[ii,jj])*int(y[ii,jj])for ii,i in enumerate(k)for jj,j in enumerate(l))
S=H=D=0
for (s,t),ks in g.items():
 a=np.stack([rs[k][2]for k in ks]);b=np.stack([rs[k][3]for k in ks]);coll[s,t]=(ks,a,b)
 x,y=dot(a,a),dot(b,b)
 S+=sums(ks,ks,x,y)
 H+=sums(ks,ks,dot(a,apply(s,a)),y)+sums(ks,ks,x,dot(b,apply(t,b)))
 D+=sums(ks,ks,dot(a,apply(s,a,True)),y)+sums(ks,ks,x,dot(b,apply(t,b,True)))
# Independently check all full global single-hop CAR signs using direct 48-mode occupancy for representative old bit patterns;
# factorization sign: for transfer B->A, annihilation B sees old A occupation; reverse A annihilation first then B creation sees A-1.
for (s,t),(ks,a,b) in coll.items():
 for i,j,d in ops:
  s2,A=change(s,a,i,d==1);t2,B=change(t,b,j,d==-1)
  if (s2,t2) not in coll:continue
  ls,C,E=coll[s2,t2]
  # Example valid local occupations with same sector counts. Check global CAR sign equals product of local signs times cross factor.
  _,src,_,_=moving(s,i,d==1);_,src2,_,_=moving(t,j,d==-1)
  if len(src)and len(src2):
   za=int(bits(s[0])[src[0]//len(bits(s[1]))])|int(bits(s[1])[src[0]%len(bits(s[1]))])<<N
   zb=int(bits(t[0])[src2[0]//len(bits(t[1]))])|int(bits(t[1])[src2[0]%len(bits(t[1]))])<<N
   xa,pa=act(za,i,d==1);xb,pb=act(zb,j,d==-1);old=za|(zb<<(2*N))
   h=act(old,j+2*N,False)if d==1 else act(old,i,False);new,p0=h
   new,p1=act(new,i,True)if d==1 else act(new,j+2*N,True)
   assert new==xa|(xb<<(2*N))
   factor=p0*p1*pa*pb
  else:continue
  H-=factor*sums(ls,ks,dot(C,A),dot(E,B))
exp=json.loads((P/sys.argv[2]).with_suffix('.certified.json').read_text())
assert S==int(exp['norm']) and H==int(exp['num']) and F(D,2*N*S)==F(exp['doublon'])
assert F(H,2*N*S)==F(exp['exact'])
print('INDEPENDENT PASS',U,total,S,H,F(D,2*N*S),'maxdot',maxdot,'rssKiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
