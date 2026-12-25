import numpy as np,sys,json,gzip,base64,struct,hashlib,math
from fractions import Fraction as F
from functools import lru_cache
from scipy.linalg import eigh
basew=json.loads(sys.argv[1]);level=int(sys.argv[2]);assert 0<=level<=3
raw=gzip.decompress(base64.b64decode(basew['data']));qhalf=np.frombuffer(raw,dtype='<i4').astype(np.int64);cnt=basew['count'];q0=np.concatenate([qhalf,basew['parity']*qhalf[:cnt//2][::-1]]);assert hashlib.sha256(q0.astype('<i4').tobytes()).hexdigest()==basew['sha256']
P=[tuple(v)for v in basew['sites']];B=[(x,y+1,i)for x,y,i in P];assert len(P)==len(B)==18 and set(P).isdisjoint(B)
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def nb(v):
 x,y,i=v;out={(x,y,(i+1)%6),(x,y,(i-1)%6)}
 for k in(i,(i-1)%6):
  dx,dy=D[k];out|={(x+dx,y+dy,(k+3)%6),(x+dx,y+dy,(k+4)%6)}
 return out
E=[(i,j)for i,a in enumerate(P)for j,b in enumerate(P)if i<j and b in nb(a)];seam=[(i,j)for i,a in enumerate(P)for j,b in enumerate(B)if b in nb(a)];assert len(E)==38 and len(seam)==12
# partition seam bipartite K2,2 components, build operator pair sets.
aa={i:tuple(sorted(j for k,j in seam if k==i))for i,j in seam};ab={j:tuple(sorted(i for i,k in seam if k==j))for i,j in seam}
links=sorted({(ab[jj[0]],jj)for i,jj in aa.items()});assert len(links)==3 and all(len(a)==len(b)==2 for a,b in links)and set(seam)=={(i,j)for a,b in links for i in a for j in b}
print('seam',links,flush=True)
@lru_cache(None)
def states(s):
 n=18;all=np.arange(1<<n,dtype=np.int64);pc=np.array([x.bit_count()for x in all],np.int8);z=all[pc==9+s];ix=np.full(1<<n,-1,np.int64);ix[z]=np.arange(len(z));return z,ix
@lru_cache(None)
def ham(s):
 z,ix=states(s);d=np.zeros(len(z),np.int64);trans=[]
 for i,j in E:
  a=(z>>i)&1;b=(z>>j)&1;d+=(2*a-1)*(2*b-1)
  m=np.flatnonzero(a!=b);dest=ix[z[m]^((1<<i)|(1<<j))];assert np.all(dest>=0);trans.append((m,dest))
 return d,trans
def H(s,x):
 d,T=ham(s);assert int(np.abs(x).max())*114<2**63
 if x.ndim==1:
  y=d*x
  for a,b in T:y[b]+=2*x[a]
 else:
  y=d[:,None]*x
  for a,b in T:y[b]+=2*x[a]
 return y
def op(s,x,edge,k):
 z,ix=states(s);t=s+k;zz,jx=states(t);y=np.zeros((len(zz),)+x.shape[1:],np.int64)
 if k==0:
  diag=sum(2*((z>>i)&1)-1 for i in edge);return (diag[:,None]*x if x.ndim==2 else diag*x)
 for i in edge:
  a=np.flatnonzero((z>>i&1)==(0 if k==1 else 1));b=jx[z[a]^(1<<i)];assert np.all(b>=0)
  y[b]+=x[a]
 return y
def rounddiv(x,k):
 d=1<<k;assert int(np.abs(x).max())+d//2<2**63
 return np.sign(x)*((np.abs(x)+d//2)//d)
def scale(x):
 # Fixed exact rescaling to keep Euclidean norm at most 2^21 and useful size near 2^20.
 norm=sum(int(v)*int(v)for v in x)
 if norm==0:return None
 while norm>2**42:
  x=rounddiv(x,1);norm=sum(int(v)**2 for v in x)
 if norm==0:return None
 while norm<2**38:
  x=x*2;norm*=4
 assert 0<norm<=2**42
 return x
q0=scale(q0);assert np.array_equal(q0[::-1],-q0)
orders={'A':sorted({a for a,b in links}),'B':sorted({b for a,b in links})}
factors={};par={}
for block,order in orders.items():
 for s in (-1,0,1):
  arr=[q0]if s==0 else [];pp=[-1]if s==0 else []
  for edge in order:
   x=scale(op(0,q0,edge,s));assert x is not None
   for k in range(level+1):
    arr.append(x);pp.append(1 if s==0 else -1)
    if k<level:
     x=scale(H(s,x)+35*x)
     assert x is not None
  factors[block,s]=np.stack(arr,axis=1);par[block,s]=np.array(pp)
 for s in (0,):assert np.array_equal(factors[block,s][::-1,:],factors[block,s]*par[block,s][None,:])
 assert np.array_equal(factors[block,-1][::-1,:],-factors[block,1])
def dot(A,B):
 # all vectors normalized factor norm^2 <=2^42, B may H*factor with operator norm≤114; integer dot exact below2^63 via Cauchy
 assert np.max(abs(A))<2**22 and np.max(abs(B))<2**30
 return (A.T@B).astype(object)
G={};HH={}
for key,X in factors.items():
 s=key[1];G[key]=dot(X,X);HH[key]=dot(X,H(s,X));assert np.array_equal(G[key],G[key].T)and np.array_equal(HH[key],HH[key].T)
terms={}
for a,b in links:
 for block,ed in [('A',a),('B',b)]:
  for s in (-1,0,1):
   for k in(-1,0,1):
    t=s+k
    if t in(-1,0,1):terms[block,ed,t,s]=dot(factors[block,t],op(s,factors[block,s],ed,k))
ks=(-1,0,1);sl={};dim=0
for s in ks:
 a=factors['A',s].shape[1];b=factors['B',-s].shape[1];sl[s]=slice(dim,dim+a*b);dim+=a*b
S=np.zeros((dim,dim),dtype=object);Hmat=S.copy()
for s in ks:
 a,b=G['A',s],G['B',-s];ss=sl[s];S[ss,ss]=np.kron(a,b);Hmat[ss,ss]=np.kron(HH['A',s],b)+np.kron(a,HH['B',-s])
 for eda,edb in links:
  for k in(-1,0,1):
   t=s+k
   if t in ks:Hmat[sl[t],ss]+=(2 if k else 1)*np.kron(terms['A',eda,t,s],terms['B',edb,-t,-s])
assert np.array_equal(Hmat,Hmat.T)and np.array_equal(S,S.T)
# use exact coefficient witness if supplied, else numerical generalized eig proposal
if len(sys.argv)>3:
 w=json.loads(sys.argv[3]);C={int(k):np.array(v,dtype=object)for k,v in w['coeff'].items()};assert w['level']==level
else:
 sf=S.astype(float);hf=Hmat.astype(float);es,V=eigh(sf);take=es>max(es)*1e-11
 T=V[:,take]/np.sqrt(es[take]);e,Fv=eigh(T.T@hf@T,subset_by_index=[0,0]);c=T@Fv[:,0];c/=np.max(abs(c));c=np.rint(c*2**30).astype(np.int64)
 C={s:c[sl[s]].reshape(factors['A',s].shape[1],factors['B',-s].shape[1]).astype(object)for s in ks}
 C[-1]=C[-1]+C[1];C[1]=C[-1].copy();C[0]*=(1+par['A',0][:,None]*par['B',0][None,:])
 print('PROPOSAL',level,dim,'rank',sum(take),float(e[0]/144),flush=True)
assert np.array_equal(C[-1],C[1])and np.array_equal(C[0],C[0]*par['A',0][:,None]*par['B',0][None,:])
c=np.concatenate([C[s].ravel()for s in ks]);Z=sum(int(x)*int(y)for x,y in zip(c,S@c));N=sum(int(x)*int(y)for x,y in zip(c,Hmat@c));assert Z>0
R=F(N,Z*144);U=F(math.ceil(R*10**9),10**9)
print('EXACT36',level,dim,'norm',Z,'num',N,'ratio',str(R),'upper',str(U),flush=True)
if len(sys.argv)>3:assert Z==int(w['norm'])and N==int(w['num'])and R==F(w['raw'])and U==F(w['upper'])
else:print('WITNESS',json.dumps(dict(level=level,coeff={str(s):C[s].tolist()for s in ks},norm=str(Z),num=str(N),raw=str(R),upper=str(U)),separators=(',',':')),flush=True)
