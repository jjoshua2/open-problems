import numpy as np,sys,json,gzip,base64,struct,hashlib,itertools,math
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter,defaultdict
from flint import fmpz_mat
P=Path(sys.argv[1]);raw=(P/'source12.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='16e1f286d9e632b14ac1bdf186f4d07ca765a55b';basew=json.loads(raw);w=json.load(open(P/'mpsD46_integer.json'));assert basew['dim']==3 and basew['parity']==1
qhalf=list(x[0]for x in struct.iter_unpack('<i',gzip.decompress(base64.b64decode(basew['data']))));q=qhalf+list(reversed(qhalf[:basew['count']//2]));assert len(q)==73789 and hashlib.sha256(struct.pack('<'+'i'*len(q),*q)).hexdigest()==basew['sha256']
base=tuple(map(tuple,basew['sites']));b0=tuple(sorted([(0,-1,1),(0,0,0),(0,0,5),(1,-1,2),(1,-1,3),(1,0,4)]));assert base==b0+tuple((x+1,y,i)for x,y,i in b0)
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def nb(v):
 x,y,i=v;out={(x,y,(i-1)%6),(x,y,(i+1)%6)}
 for k in(i,(i-1)%6):
  dx,dy=D[k];out.update((x+dx,y+dy,(k+j)%6)for j in (3,4))
 return out
E=[(i,j)for i,a in enumerate(base)for j,b in enumerate(base)if i<j and b in nb(a)];assert len(E)==24 and list(map(tuple,basew['bonds']))==E
coords=list(map(tuple,w['coords']));nx,ny=w['nx'],w['ny'];assert(nx,ny)==(4,6)and set(coords)==set(itertools.product(range(nx),range(ny)))and len(coords)==24
sites=[(x+2*a,y+b,i)for a,b in coords for x,y,i in base];assert len(set(sites))==288;idx={t:i for i,t in enumerate(sites)}
edges={tuple(sorted((i,idx[v])))for i,t in enumerate(sites)for v in nb(t)if v in idx};assert len(edges)==808
internal=[(i,j)for i,j in edges if i//12==j//12];assert len(internal)==24*24 and all((i%12,j%12)in E for i,j in internal)
seam=defaultdict(set)
for i,j in edges:
 a,b=i//12,j//12
 if a!=b:seam[a,b].add((i%12,j%12))
assert sum(map(len,seam.values()))==232
# Independently infer complete bipartite connected components per tile interface, no hard-coded face group.
groups=[]
for (a,b),pairs in seam.items():
 left={i for i,j in pairs};right={j for i,j in pairs};seen=set()
 for i in sorted(left):
  if i in seen:continue
  J={j for k,j in pairs if k==i};I={k for k,j in pairs if j in J};assert len(I)==len(J)==2 and {(k,j)for k,j in pairs if k in I}==set(itertools.product(I,J));seen|=I;groups.append((a,b,tuple(sorted(I)),tuple(sorted(J))))
 assert seen==left
assert len(groups)==58 and {(a,b,i,j)for a,b,I,J in groups for i in I for j in J}=={(a,b,i,j)for (a,b),v in seam.items()for i,j in v}
off={i:(x,y)for x,y,i in b0};assert sorted(off)==list(range(6))
for L,M in[(16,12),(24,18)]:
 allsites=list(itertools.product(range(L),range(M),range(6)));own={}
 for x,y,i in allsites:
  u,v=off[i];a,b=(x-u)%L,(y-v)%M;own[x,y,i]=a//8,b//6
 cnt=Counter(own.values());assert len(cnt)==L*M//48 and set(cnt.values())=={288}
 ee={tuple(sorted((s,(x%L,y%M,i))))for s in allsites for x,y,i in nb(s)};deg=Counter(v for e in ee for v in e);inn=Counter(own[a]for a,b in ee if own[a]==own[b])
 assert set(deg.values())=={6}and len(deg)==len(allsites) and set(inn.values())=={808}and len(inn)==len(cnt)and len(ee)==864*len(cnt)
 print('independent geometry',L,M,'808 internal,56 crossing,58 face seams',flush=True)
# Independent local integer projections in separate fixed Mz sector arrays (no 531441 x 31 full stack).
dim=3;n=12;codes=np.arange(3**n,dtype=np.int64);pows=np.array([3**i for i in range(n)],np.int64);digits=(codes[:,None]//pows[None,:])%3;mz=digits.sum(1)-12
@lru_cache(None)
def sector(s):
 S=codes[mz==s];dg=digits[mz==s];index=np.full(3**n,-1,np.int64);index[S]=np.arange(len(S));return S,dg,index
def op(s,X,k,t):
 S,dg,ix=sector(s)
 if t=='Z':return (dg[:,k]-1)[:,None]*X
 z=1 if t=='P' else -1;T,_,jx=sector(s+z);a=np.flatnonzero((dg[:,k]+z>=0)&(dg[:,k]+z<3));b=jx[S[a]+z*pows[k]];assert np.all(b>=0)
 Y=np.zeros((len(T),X.shape[1]),np.int64);Y[b]=X[a];return Y
def Happly(s,X):
 S,dg,ix=sector(s);assert int(np.abs(X).max())*72<2**63
 diag=sum((dg[:,a]-1)*(dg[:,b]-1)for a,b in E);Y=diag[:,None]*X
 for a,b in E:
  for z in(-1,1):
   i=np.flatnonzero((dg[:,a]+z>=0)&(dg[:,a]+z<3)&(dg[:,b]-z>=0)&(dg[:,b]-z<3));j=ix[S[i]+z*(pows[a]-pows[b])];assert np.all(j>=0);Y[j]+=X[i]
 return Y
def dot(A,B):
 # 16-bit signed digit dot, independent base; exact int64 absolute partial-sum bound.
 assert len(A)==len(B) and len(A)*(2**16-1)**2<2**63 and int(np.abs(A).max())<2**62 and int(np.abs(B).max())<2**62
 def chunks(X):
  s=np.sign(X);x=np.abs(X);out=[]
  while np.any(x):out.append(s*(x&65535));x>>=16
  return out
 X=chunks(A);Y=chunks(B);out=np.zeros((A.shape[1],B.shape[1]),object)
 for i,a in enumerate(X):
  for j,b in enumerate(Y):out+=(a.T@b).astype(object)*2**(16*(i+j))
 return out
keys=list(map(tuple,w['keys']));assert len(keys)==67 and keys[0]==(-1,'I',0) and all(p in (0,1) for k,t,p in keys)
assert len(set(keys))==len(keys)
shift={'I':0,'Z':0,'P':1,'M':-1,**{'D'+str(i):0 for i in range(12)}};basevec=np.array(q,np.int64)[:,None];assert np.array_equal(basevec,basevec[::-1]);rows={s:[i for i,k in enumerate(keys)if shift[k[1]]==s]for s in(-1,0,1)}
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
 else:X=op(0,basevec,k,t)
 cache[k,t,p]=X;cols.append(X)
pp=[keys.index((k,{'I':'I','Z':'Z','P':'M','M':'P'}.get(t,t),p))for k,t,p in keys];sig=[-1 if t=='Z'else 1 for k,t,p in keys]
for i,k in enumerate(keys):assert np.array_equal(cols[pp[i]],sig[i]*cols[i][::-1])and len(cols[i])==len(sector(shift[k[1]])[0])
V={s:np.concatenate([cols[i]for i in js],axis=1)for s,js in rows.items()}
G=np.zeros((67,67),object);H=np.zeros_like(G)
for s,js in rows.items():
 G[np.ix_(js,js)]=dot(V[s],V[s]);H[np.ix_(js,js)]=dot(V[s],Happly(s,V[s]))
assert np.array_equal(G,G.T)and np.array_equal(H,H.T)and G[0,0]>0  and G[0,0]>0
ops={}
for k in sorted({i for a,b,I,J in groups for i in I+J}):
 for t in 'ZPM':
  z=shift[t];O=np.zeros((67,67),dtype=object)
  for s,js in rows.items():
   if s+z not in rows:continue
   O[np.ix_(rows[s+z],js)]=dot(V[s+z],op(s,V[s],k,t))
  ops[k,t]=O
for k in {k for k,t in ops}:
 assert np.array_equal(ops[k,'P'].T,ops[k,'M'])and np.array_equal(ops[k,'Z'],ops[k,'Z'].T)
print('independent sector-projected local matrices, exact flip and CAR PASS',flush=True)
# Read exact MPS, check charge masks and projected flip. Reverse sweep transfer with open face channels.
qs=w['q'];assert len(qs)==25 and qs[0]==qs[-1]==[0]
A=[];B=[]
for k,tw in enumerate(w['tensors']):
 sh=tuple(tw['shape']);assert sh==(len(qs[k]),67,len(qs[k+1]));assert tw["encoding"]=="gzip-i4-le"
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
for a,b,I,J in groups:
 for t,u in [('Z','Z'),('P','M'),('M','P')]:terms.append((a,b,FM(sum(ops[i,t]for i in I)),FM(sum(ops[j,u]for j in J))))
assert len(terms)==174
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
 for k in reversed(range(24)):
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
Z=n0+n1;N=h0+h1;assert Z>0;e=F(N,288*Z);u=F(math.ceil(e*10**9),10**9)
print('INDEPENDENT EXACT REVERSE FLINT PASS','upper',str(u),'raw',str(4*u),'ratioSHA',hashlib.sha256(str(e).encode()).hexdigest(),flush=True)
print('self/cross hash',hashlib.sha256(('|'.join(map(str,(n0,h0,n1,h1)))).encode()).hexdigest(),flush=True)
ref=json.loads(Path(sys.argv[2]).read_text().splitlines()[-1])
assert [str(x)for x in(n0,h0,n1,h1)]==[ref[k]for k in("norm_self","H_self","norm_cross","H_cross")]
assert F(ref['rayleigh'])==e and F(ref['upper'])==u==F('-1.490152064')
print("EXACT COMPONENT MATCH PASS",flush=True)
