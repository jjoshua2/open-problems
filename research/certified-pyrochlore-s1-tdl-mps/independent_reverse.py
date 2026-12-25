import numpy as np,sys,json,gzip,base64,struct,hashlib,itertools,math
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter,defaultdict
from flint import fmpz_mat
P=Path(sys.argv[1]);raw=(P/'pair_q.npy').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='51fea720e2f734ab747054f7fabf36475c6bf03e1d0f7dafc41df6cae2b0bc28'
q=np.load(P/'pair_q.npy',allow_pickle=False);assert q.dtype==np.int64 and q.shape==(73789,) and max(abs(int(x))for x in q)*24<2**62
basew=json.load(open(P/'geometry.json'));w=json.load(open(P/'pyroF221_integer.json'));graph=w['graph']
raw=(P/'official.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='01d13f6993f650371be90c57fb622f8605c7de65'
D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(a,k):return tuple(x*k for x in a)
def det3(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def tag(p):return (p[2]%2,(p[0]+3*p[1]+p[2])%6)
def label(p):return 6*tag(p)[0]+tag(p)[1]
# Independent closed-form six physical diamond edges around 3-direction loops.
def ring(k):
 u,v,w=list(itertools.combinations(range(4),3))[k]
 p=sub(D[u],D[v]);r=sub(D[w],D[v])
 return (((0,0,0),u),(p,v),(p,w),(r,u),(r,v),((0,0,0),w))
labels=basew['labels'];offsets=list(map(tuple,json.load(open(P/'block_geometry.json'))['offsets']))
rings=[tuple((add(offsets[i],x),j)for x,j in ring(k))for i,(k,t)in enumerate(labels)]
assert all(label(offsets[i])==t for i,(k,t)in enumerate(labels))
# Distinct quotient tags characterize all physical edge types in kernel coset.
assert {(tag((x,0,z)),i)for x in range(6)for z in (0,1)for i in range(4)}=={(tag(x),i)for r in rings for x,i in r}
assert sum(map(len,rings))==48
basis=list(map(tuple,graph['basis']));assert abs(det3(*basis))==12 and all(tag(b)==(0,0)for b in basis)
# Every kernel translate represented, index determinant equal to number of tag cosets.
pairs=basew['pairs'];used=[]
base=[]
for a,j,b,k,delta in pairs:
 assert add(offsets[a],tuple(delta))==offsets[b];used.extend([a,b])
 loc=tuple(rings[a][(j-1+i)%6]for i in range(6))+tuple(rings[b][(k-1+i)%6]for i in range(6))
 base.append(loc)
assert sorted(used)==list(range(8))
def nb(s):
 x,i=s;return {(x,k)for k in range(4)if k!=i}|{(add(x,sub(D[i],D[k])),k)for k in range(4)if k!=i}
E=sorted(map(tuple,basew['internal_edges']))
for loc in base:
 assert len(set(loc))==12
 assert [(i,j)for i,a in enumerate(loc)for j,b in enumerate(loc)if i<j and b in nb(a)]==E
assert len(E)==16
coords=list(map(tuple,w['coords']));shape=graph['shape'];assert shape==[2,2,1] and len(coords)==16 and set(coords)==set(itertools.product(range(2),range(2),range(1),range(4))) and coords==list(map(tuple,graph['coords']))
def translate(c):return tuple(sum(c[k]*basis[k][j]for k in range(3))for j in range(3))
sites=[(add(x,translate(c)),i)for c in coords for x,i in base[c[3]]]
assert len(set(sites))==192;idx={s:i for i,s in enumerate(sites)}
edges={tuple(sorted((i,idx[v])))for i,s in enumerate(sites)for v in nb(s)if v in idx};assert len(edges)==424
assert sum(i//12==j//12 for i,j in edges)==16*16
# Independent tetra-endpoint grouping from all actual diamond edges.
T=defaultdict(list)
for i,(x,j)in enumerate(sites):T[x,0].append(i);T[add(x,D[j]),1].append(i)
groups=[];flat=set()
for z,vs in T.items():
 by=defaultdict(list)
 for i in vs:by[i//12].append(i%12)
 if len(by)>1:
  assert len(by)==2 and set(map(len,by.values()))=={2}
  a,b=sorted(by);I,J=tuple(sorted(by[a])),tuple(sorted(by[b]))
  groups.append((a,b,I,J));flat.update((a*12+i,b*12+j)for i in I for j in J)
assert flat=={(i,j)for i,j in edges if i//12!=j//12}and len(groups)==42
assert {(a,b,I,J)for a,b,I,J in groups}=={(a,b,tuple(sorted(I)),tuple(sorted(J)))for a,b,I,J in graph['links']}
# Exact supercell quotient via integer Cramer residues, independent torus sizes 2 and 3.
B=[mul(b,k)for b,k in zip(basis,shape)]
def periodic(n):
 b=[mul(x,n)for x in B];d=abs(det3(*b))
 def res(x):
  return tuple(det3(*(b[:i]+[x]+b[i+1:]))%d for i in range(3))
 own={}
 for c in itertools.product(range(n),repeat=3):
  t=(0,0,0)
  for i in range(3):t=add(t,mul(B[i],c[i]))
  for p,i in sites:
   key=(res(add(p,t)),i);assert key not in own;own[key]=c
 assert len(own)==4*d==192*n**3
 # Build exact quotient neighbors from representative absolute p values.
 deg=Counter();inn=Counter();ed=set()
 for c in itertools.product(range(n),repeat=3):
  t=(0,0,0)
  for j in range(3):t=add(t,mul(B[j],c[j]))
  for p,i in sites:
   x=add(p,t);s=(res(x),i)
   for y,j in nb((x,i)):
    key=(res(y),j);assert key in own and key!=s
    e=tuple(sorted((s,key)));ed.add(e)
 for a,b in ed:
  deg[a]+=1;deg[b]+=1
  if own[a]==own[b]:inn[own[a]]+=1
 assert len(deg)==len(own)and set(deg.values())=={6}and len(ed)==576*n**3 and set(inn.values())=={424}and len(inn)==n**3
 print('INDEPENDENT supercell quotient',n,'192 sites/block,424 internal,152 crossing,42 face seams',flush=True)
periodic(2);periodic(3)
# Independent local integer projections in separate fixed Mz sector arrays (no 531441 x 31 full stack).
dim=3;n=12;codes=np.arange(3**n,dtype=np.int64);pows=np.array([3**(11-i) for i in range(n)],np.int64);digits=(codes[:,None]//pows[None,:])%3;mz=digits.sum(1)-12
@lru_cache(None)
def sector(s):
 S=codes[mz==s];dg=digits[mz==s];index=np.full(3**n,-1,np.int64);index[S]=np.arange(len(S));return S,dg,index
def op(s,X,k,t):
 S,dg,ix=sector(s)
 if t=='Z':return (dg[:,k]-1)[:,None]*X
 z=1 if t=='P' else -1;T,_,jx=sector(s+z);a=np.flatnonzero((dg[:,k]+z>=0)&(dg[:,k]+z<3));b=jx[S[a]+z*pows[k]];assert np.all(b>=0)
 Y=np.zeros((len(T),X.shape[1]),np.int64);Y[b]=X[a];return Y
def port(s,X,k,t):
 j=6*(k//6)+(k+1)%6
 assert int(np.abs(X).max())*2<2**62
 return op(s,X,k,t)+op(s,X,j,t)
def Happly(s,X):
 S,dg,ix=sector(s);assert int(np.abs(X).max())*72<2**63
 diag=sum((dg[:,a]-1)*(dg[:,b]-1)for a,b in E);Y=diag[:,None]*X
 for a,b in E:
  for z in(-1,1):
   i=np.flatnonzero((dg[:,a]+z>=0)&(dg[:,a]+z<3)&(dg[:,b]-z>=0)&(dg[:,b]-z<3));j=ix[S[i]+z*(pows[a]-pows[b])];assert np.all(j>=0);Y[j]+=X[i]
 return Y
def dot(A,B):
 # 20-bit signed digit dot, independent base; exact int64 absolute partial-sum bound.
 assert len(A)==len(B) and len(A)*(2**20-1)**2<2**63 and int(np.abs(A).max())<2**62 and int(np.abs(B).max())<2**62
 def chunks(X):
  s=np.sign(X);x=np.abs(X);out=[]
  while np.any(x):out.append(s*(x&1048575));x>>=20
  return out
 X=chunks(A);Y=chunks(B);out=np.zeros((A.shape[1],B.shape[1]),object)
 for i,a in enumerate(X):
  for j,b in enumerate(Y):out+=(a.T@b).astype(object)*2**(20*(i+j))
 return out
keys=list(map(tuple,w['keys']));assert len(keys)==96 and keys[0]==(-1,'I',0) and all(p in (0,1) for k,t,p in keys)
assert len(set(keys))==len(keys)
shift={'I':0,'Z':0,'P':1,'M':-1,**{t+str(i):0 for t in 'DF' for i in range(12)}};basevec=np.array(q,np.int64)[:,None];assert np.array_equal(basevec,basevec[::-1]);rows={s:[i for i,k in enumerate(keys)if shift[k[1]]==s]for s in(-1,0,1)}
cols=[];cache={}
for k,t,p in keys:
 if p:
  X=cache[k,t,0];assert int(np.abs(X).max())*90<2**62
  X=Happly(shift[t],X)+18*X
 elif t=='I':X=basevec
 elif t.startswith('D'):
  j=int(t[1:]);assert k!=j and 0<=k<12 and 0<=j<12
  X=op(0,op(0,basevec,j,'Z'),k,'Z')
  X+=op(1,op(0,basevec,j,'P'),k,'M')
  X+=op(-1,op(0,basevec,j,'M'),k,'P')
 elif t.startswith('F'):
  j=int(t[1:]);assert 0<=k<6<=j<12 and int(np.abs(basevec).max())*12<2**62
  X=port(0,port(0,basevec,j,'Z'),k,'Z')+port(1,port(0,basevec,j,'P'),k,'M')+port(-1,port(0,basevec,j,'M'),k,'P')
 else:X=port(0,basevec,k,t)
 cache[k,t,p]=X;cols.append(X)
pp=[keys.index((k,{'I':'I','Z':'Z','P':'M','M':'P'}.get(t,t),p))for k,t,p in keys];sig=[-1 if t=='Z'else 1 for k,t,p in keys]
for i,k in enumerate(keys):assert np.array_equal(cols[pp[i]],sig[i]*cols[i][::-1])and len(cols[i])==len(sector(shift[k[1]])[0])
V={s:np.concatenate([cols[i]for i in js],axis=1)for s,js in rows.items()}
G=np.zeros((96,96),object);H=np.zeros_like(G)
for s,js in rows.items():
 G[np.ix_(js,js)]=dot(V[s],V[s]);H[np.ix_(js,js)]=dot(V[s],Happly(s,V[s]))
assert np.array_equal(G,G.T)and np.array_equal(H,H.T)and G[0,0]>0  and G[0,0]>0
ops={}
for k in range(12):
 if k%6==0:continue
 for t in 'ZPM':
  z=shift[t];O=np.zeros((96,96),dtype=object)
  for s,js in rows.items():
   if s+z not in rows:continue
   O[np.ix_(rows[s+z],js)]=dot(V[s+z],port(s,V[s],k,t))
  ops[k,t]=O
for k in {k for k,t in ops}:
 assert np.array_equal(ops[k,'P'].T,ops[k,'M'])and np.array_equal(ops[k,'Z'],ops[k,'Z'].T)
print('independent sector-projected local matrices, exact flip and spin ladder adjoints PASS',flush=True)
# Read exact MPS, check charge masks and projected flip. Reverse sweep transfer with open face channels.
qs=w['q'];assert len(qs)==17 and qs[0]==qs[-1]==[0]
A=[];B=[]
for k,tw in enumerate(w['tensors']):
 sh=tuple(tw['shape']);assert sh==(len(qs[k]),96,len(qs[k+1]));assert tw["encoding"]=="gzip-i4-le"
 rawt=gzip.decompress(base64.b64decode(tw["data"],validate=True))
 assert hashlib.sha256(rawt).hexdigest()==tw["sha256"] and len(rawt)==4*math.prod(sh)
 T=np.frombuffer(rawt,dtype="<i4").reshape(sh).astype(object)
 for l,p,r in zip(*np.nonzero(T)):assert qs[k][l]+shift[keys[p][1]]==qs[k+1][r]
 A.append(T)
 TT=T[:,pp,:]*np.array(sig,object)[None,:,None]
 for l,p,r in zip(*np.nonzero(TT)):assert -qs[k][l]+shift[keys[p][1]]==-qs[k+1][r]
 B.append(TT)
FM=lambda x:fmpz_mat(x.shape[0],x.shape[1],[int(v)for v in x.flat])
Gf,Hf=FM(G),FM(H);terms=[]
def port_id(I):
 k=[i for i in I if 6*(i//6)+(i+1)%6 in I];assert len(k)==1 and k[0]%6!=0;return k[0]
for a,b,I,J in groups:
 for t,u in [('Z','Z'),('P','M'),('M','P')]:terms.append((a,b,FM(ops[port_id(I),t]),FM(ops[port_id(J),u])))
assert len(terms)==126
starts=defaultdict(list);ends=defaultdict(list)
for i,(a,b,L,R)in enumerate(terms):starts[b].append(i);ends[a].append(i)
def plan(bra,ket):
 la,d,ra=bra.shape;lb,dd,rb=ket.shape;assert d==dd
 return (la,lb,d,ra,rb,FM(bra.reshape(la,d*ra)),FM(ket.reshape(lb*d,rb)))
def pre(R,pl):
 la,lb,d,ra,rb,A0,B0=pl
 U=B0*R.transpose();u=U.entries();return fmpz_mat(d,lb*ra,[u[(b*d+j)*ra+a]for j in range(d)for b in range(lb)for a in range(ra)])
def finish(X,O,pl):
 la,lb,d,ra,rb,A0,B0=pl
 Y=O*X;y=Y.entries()
 return A0*fmpz_mat(lb,d*ra,[y[(j*lb+b)*ra+a]for b in range(lb)for j in range(d)for a in range(ra)]).transpose()
def run(bra,ket,label):
 N=fmpz_mat(1,1,[1]);He=fmpz_mat(1,1,[0]);active={}
 for k in reversed(range(16)):
  pl=plan(bra[k],ket[k]);preN=pre(N,pl);Hnew=finish(pre(He,pl),Gf,pl)+finish(preN,Hf,pl)
  new={}
  for j,X in active.items():
   a,b,L,R=terms[j];assert a<=k<b
   Y=pre(X,pl)
   if a==k:Hnew+=finish(Y,L,pl)
   else:new[j]=finish(Y,Gf,pl)
  for j in starts[k]:
   a,b,L,R=terms[j];assert a<k==b;new[j]=finish(preN,R,pl)
  active=new;N=finish(preN,Gf,pl);He=Hnew
  if k%4==0:print(label,'reverse site',k,flush=True)
 assert not active and N.nrows()==He.nrows()==1 and N.ncols()==He.ncols()==1
 return int(N[0,0]),int(He[0,0])
n0,h0=run(A,A,'self');n1,h1=run(A,B,'flip')
Z=n0+n1;N=h0+h1;assert Z>0;e=F(N,192*Z);u=F(math.ceil(e*10**9),10**9)
print('INDEPENDENT EXACT REVERSE FLINT PASS','upper',str(u),'raw',str(4*u),'ratioSHA',hashlib.sha256(str(e).encode()).hexdigest(),flush=True)
print('self/cross hash',hashlib.sha256(('|'.join(map(str,(n0,h0,n1,h1)))).encode()).hexdigest(),flush=True)
ref=json.loads(Path(sys.argv[2]).read_text().splitlines()[-1])
assert [str(x)for x in(n0,h0,n1,h1)]==[ref[k]for k in("norm_self","H_self","norm_cross","H_cross")]
assert F(ref['rayleigh'])==e and F(ref['upper'])==u==F('-1.461269036')
print("EXACT COMPONENT MATCH PASS",flush=True)
