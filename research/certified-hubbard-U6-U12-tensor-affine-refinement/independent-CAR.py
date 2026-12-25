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
  z=v.astype(np.int64).reshape(D.shape);w=D*z
  if not Donly:w=U*w+A@z+(B@z.T).T
  out.append(w.ravel())
 return np.array(out)
@lru_cache(4)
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
 out=np.zeros(a.shape[:-1]+(len(bits(t[0]))*len(bits(t[1])),),dtype=a.dtype);out[...,j]=a[...,i]*z
 return t,out
def read(s):
 filename=f'q_{U}_{X}_{Y}_{s[0]}_{s[1]}_small.npy';q=np.load(P/filename,allow_pickle=False);m=json.loads((P/'q_manifest.json').read_text())
 assert q.dtype==np.int16 and hashlib.sha256(q.astype('<i2').tobytes()).hexdigest()==m[filename]
 return q.astype(np.int32)
a0,b0=tuple(record['sa']),tuple(record['sb']);A0,B0=read(a0),read(b0)

def packed(v):
 assert int(np.max(np.abs(v)))<2**31
 return v.astype(np.int32)
def Hcap(s,v):return packed(apply(s,v[None,:])[0])
def Hround(s,v):
 w=apply(s,v[None,:])[0]
 return packed(np.sign(w)*((np.abs(w)+32)//64))
ops=[(i+sp*N,j+sp*N,d)for i,j in [((X-1)*Y+k,k)for k in range(Y)]for sp in (0,1)for d in (-1,1)]
paths=[];groups=defaultdict(lambda:({},{},[],[]));total=tuple(x+y for x,y in zip(a0,b0))
def add(s,t,a,b,path):
 assert tuple(x+y for x,y in zip(s,t))==total
 k=len(paths);paths.append(list(path));ga,gb,aa,bb=groups[s,t]
 for vec,gg,l in ((a,ga,aa),(b,gb,bb)):
  h=hashlib.sha256(vec.astype('<i8').tobytes()).hexdigest()
  if h in gg:assert np.array_equal(vec,l[gg[h][1]])
  else:gg[h]=(k,len(l));l.append(packed(vec))
add(a0,b0,A0,B0,())
first=[]
for z,(i,j,d)in enumerate(ops):
 s,a=change(a0,A0,i,d==1);t,b=change(b0,B0,j,d==-1)
 if a is not None and b is not None and np.any(a) and np.any(b):
  add(s,t,a,b,(z,));first.append((s,t,a,b,z))
second=[]
for s,t,a,b,z in first:
 for k in (0,1):
  aa=Hcap(s,a)if k==0 else a;bb=Hcap(t,b)if k==1 else b
  add(s,t,aa,bb,(z,k));second.append((s,t,aa,bb,z,k))
assert record['mode']=='relax_second_all_krylov'
for s,t,a,b,z in first:
 i,j,d=ops[z]
 for zz,(ii,jj,dd)in enumerate(ops):
  if zz<z and not (i==ii and d==-dd):continue
  s2,aa=change(s,a,ii,dd==1);t2,bb=change(t,b,jj,dd==-1)
  if aa is not None and bb is not None and np.any(aa) and np.any(bb):add(s2,t2,aa,bb,(z,zz,2))
for s,t,a,b,z,k in second:
 aa=Hround(s,a)if k==0 else a;bb=Hround(t,b)if k==1 else b
 add(s,t,aa,bb,(z,k,3))
assert paths==record['paths'];del first,second;moving.cache_clear()
print('independent path manifest',len(paths),'unique factors',sum(len(a)+len(b)for _,_,a,b in groups.values()),'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
tab={};S=H=D=0;maxdot=0
def dot(a,b):
 global maxdot
 # Bounded-memory independent dot: exact norm and block of 6 rows to avoid whole factor casts.
 def norm(z):
  best=0
  for i in range(0,len(z),6):
   v=z[i:i+6].astype(np.int64,copy=False)
   if int(np.abs(v).max())**2*v.shape[1]<2**63:
    val=int((v*v).sum(1).max())
   else:val=max(sum(int(t)*int(t)for t in row)for row in v)
   best=max(best,val)
  return best
 bound=math.isqrt(norm(a)*norm(b));maxdot=max(maxdot,bound);assert bound<2**63
 C=np.zeros((len(a),len(b)),dtype=object)
 for i in range(0,len(a),6):
  aa=a[i:i+6].astype(np.float64 if bound<=2**53 else np.int64)
  for j in range(0,len(b),6):
   bb=b[j:j+6].astype(aa.dtype);z=aa@bb.T
   if bound<=2**53:assert np.all(np.isfinite(z))and np.all(z==np.rint(z))
   C[i:i+len(aa),j:j+len(bb)]=z.astype(np.int64).astype(object)
 return C
def applydot(A,s,Donly=False):
 C=np.zeros((len(A),len(A)),dtype=object)
 for j in range(0,len(A),6):
  B=apply(s,A[j:j+6],Donly);C[:,j:j+len(B)]=dot(A,B)
 return C
def changedot(E,A,s,k,add):
 C=np.zeros((len(E),len(A)),dtype=object)
 for j in range(0,len(A),6):
  _,B=change(s,A[j:j+6],k,add);C[:,j:j+len(B)]=dot(E,B)
 return C
def inner(Cd,Cs,X,Y):
 # independent contraction order: multiply X^T Cd Y, elementwise contract against Cs
 Z=X.T@Cd@Y
 return sum(int(v)*int(w)for v,w in zip(Z.flat,Cs.flat))
for rec,(key,ls)in zip(record['sectors'],sorted(groups.items())):
 s,t=key;ga,gb,aa,bb=ls;assert list(s)==rec['s']and list(t)==rec['t'] and [v[0]for v in ga.values()]==rec['ia']and [v[0]for v in gb.values()]==rec['ib']
 A=np.stack(aa);B=np.stack(bb);C=np.array(rec['q'],dtype=object);assert C.shape==(len(A),len(B));aa.clear();bb.clear()
 X,Y=dot(A,A),dot(B,B);HA=applydot(A,s);HB=applydot(B,t);DA=applydot(A,s,True);DB=applydot(B,t,True)
 assert np.array_equal(HA,HA.T)and np.array_equal(HB,HB.T)
 S+=inner(C,C,X,Y);H+=inner(C,C,HA,Y)+inner(C,C,X,HB);D+=inner(C,C,DA,Y)+inner(C,C,X,DB)
 tab[s,t]=(A,B,C)
for (s,t),(A,B,C)in tab.items():
 for i,j,d in ops:
  s2,_,_,_=moving(s,i,d==1);t2,_,_,_=moving(t,j,d==-1)
  if (s2,t2)not in tab:continue
  E,Fm,Cd=tab[s2,t2]
  _,src,_,_=moving(s,i,d==1);_,src2,_,_=moving(t,j,d==-1)
  if not len(src)or not len(src2):continue
  za=int(bits(s[0])[src[0]//len(bits(s[1]))])|int(bits(s[1])[src[0]%len(bits(s[1]))])<<N
  zb=int(bits(t[0])[src2[0]//len(bits(t[1]))])|int(bits(t[1])[src2[0]%len(bits(t[1]))])<<N
  xa,pa=act(za,i,d==1);xb,pb=act(zb,j,d==-1);old=za|(zb<<(2*N))
  y,p0=act(old,j+2*N,False)if d==1 else act(old,i,False);y,p1=act(y,i,True)if d==1 else act(y,j+2*N,True)
  assert y==xa|(xb<<(2*N));factor=p0*p1*pa*pb
  H-=factor*inner(Cd,C,changedot(E,A,s,i,d==1),changedot(Fm,B,t,j,d==-1))
exp=json.loads((P/sys.argv[2]).with_suffix('.certified.json').read_text())
assert S==int(exp['norm']) and H==int(exp['num']) and F(D,2*N*S)==F(exp['doublon']) and F(H,2*N*S)==F(exp['exact'])
print('INDEPENDENT TENSOR PASS',U,total,'norm',S,'num',H,'D',F(D,2*N*S),'maxdot',maxdot,'rssKiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
