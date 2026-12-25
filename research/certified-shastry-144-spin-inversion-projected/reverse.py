# Independent reverse-chain rotation cross contraction; exact alternate local CAR spin assembly and signed digits
import os,time,json,hashlib,gzip,base64
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from fractions import Fraction as F
from flint import fmpz_mat
from itertools import combinations,product
from exact_transfer import charge_sparse
from pathlib import Path
assert __debug__
q=np.load('seed_q.npy');assert hashlib.sha256(Path('seed_q.npy').read_bytes()).hexdigest()=='08740b361090ec03c623c1a2969dba6a8fb878f2861cabc3f51c7db307ade699'
assert int(np.max(abs(q)))*(3*(24*4+4*5)+130)*5 < 2**62 # separately executed guard: 224739859460
raw=Path('selected_integer.json').read_bytes();assert hashlib.sha256(raw).hexdigest()=='dcab064a2de69fb9aea4d455de71e77c10f0a6ebb02270daec9e06b949e7b110';w=json.loads(raw)
B=9;P=list(product(range(4),range(1,5)));ext=[i for i,(x,y) in enumerate(P)if x in (0,3)or y in (1,4)]
cs=list(map(tuple,w['graph']['coords']));assert cs==list(product(range(3),repeat=2))
# build full weighted graph from explicit axis and dimer edge construction independently
def graph(nx,ny):
 e={}
 def add(a,b,W):
  if 0<=b[0]<nx and 1<=b[1]<=ny:
   key=tuple(sorted((a,b)))
   assert key not in e or e[key]==W
   e[key]=W
 for x,y in product(range(nx),range(1,ny+1)):
  for a,b in [(1,0),(0,1)]:add((x,y),(x+a,y+b),4)
  # diagonals unique from x even to x+1; if y even NW/SE other orientation as physical
  if x%2==0:add((x,y),(x+(-1)**y,y+1),5)
 return e
Gphys=graph(12,12)
# Independent dimer generation check actual parity: even x with even y -> x+1,y+1; even x odd y -> x-1,y+1
assert sum(v==4 for v in Gphys.values())==264 and sum(v==5 for v in Gphys.values())==60
rotg=lambda a:(11-a[0],13-a[1])
assert all(Gphys[tuple(sorted(map(rotg,k))) ]==v for k,v in Gphys.items())
gloc=graph(4,4);edges=[(P.index(a),P.index(b),v) for (a,b),v in gloc.items()]
assert len(edges)==28
loc={ (4*x+i,4*y+j):(k,u) for k,(x,y) in enumerate(cs)for u,(i,j) in enumerate(P)}
cross=[]
for (a,b),v in Gphys.items():
 i,u=loc[a];j,t=loc[b]
 if i!=j:
  if i>j:i,j,u,t=j,i,t,u
  cross.append((i,j,u,t,v))
assert sorted(cross)==sorted(map(tuple,w['graph']['links']))
assert len(Gphys)==324 and 40*B-len(Gphys)==36
# periodic tile crossing count actual 2x2 array periods 24; every edge once
tor=set()
for x,y in product(range(24),range(1,25)):
 for dx,dy,W in [(1,0,4),(0,1,4)]+([(1 if y%2==0 else -1,1,5)]if x%2==0 else []):
  a=(x,y);b=((x+dx)%24,((y-1+dy)%24)+1)
  tor.add((tuple(sorted((a,b))),W))
assert len(tor)==4*360
assert sum((a[0]//12,(a[1]-1)//12)!=(b[0]//12,(b[1]-1)//12) for (a,b),W in tor)==4*36
print('independent geometry exact',len(Gphys),len(cross),len(tor),flush=True)
word=np.arange(65536,dtype=np.int64);digits=np.array([(word>>i)&1 for i in range(16)]);ch=digits.sum(axis=0)-8
rot=np.array([int(format(i,'016b')[::-1],2)for i in word]);assert np.array_equal(rot[rot],word) and np.array_equal(ch[rot],ch) and np.max(abs(q-q[rot]))==1
def op(V,i,t):
 if t=='Z':return V*(2*digits[i]-1).reshape((len(word),)+(1,)*(V.ndim-1))
 out=np.zeros_like(V);s=int(t=='P');p=word[digits[i]!=s];out[p^(1<<i)]=V[p];return out
def localH(V):
 D=np.zeros(len(word),np.int64)
 for i,j,v in edges:D+=v*(2*digits[i]-1)*(2*digits[j]-1)
 O=V*D.reshape((len(word),)+(1,)*(V.ndim-1))
 for i,j,v in edges:
  ids=word[digits[i]!=digits[j]];O[ids]+=(2*v)*V[ids^(1<<i)^(1<<j)]
 return O
keys=[(0,'I',0)]+[(i,t,k)for i in ext for t in 'ZPM' for k in (0,1)]+[(i,'C',j)for i,j in combinations(ext,2)]
assert keys==list(map(tuple,w['keys']))
ph=[1 if t=='P' else -1 if t=='M' else 0 for i,t,j in keys]
cols=[]
for i,t,j in keys:
 if t=='I':v=q
 elif t=='C':v=op(op(q,i,'Z'),j,'Z')+2*op(op(q,i,'P'),j,'M')+2*op(op(q,i,'M'),j,'P')
 else:
  v=op(q,i,t)
  if j:v=localH(v)+130*v
 cols.append(v)
A=np.column_stack(cols);AR=A[rot]
# direct local integer signed-limb contraction, distinct split radix
def dot(X,Y):
 base=1<<18;assert X.dtype==Y.dtype==np.int64 and X.shape[0]==Y.shape[0]
 L=X.shape[0];assert L*(base-1)**2<1<<53
 def pieces(z):
  sg=np.sign(z);absz=np.abs(z);r=[]
  while np.any(absz):r.append((absz%base)*sg);absz//=base
  return r
 out=np.zeros((X.shape[1],Y.shape[1]),object)
 for i,v in enumerate(pieces(X)):
  for j,w0 in enumerate(pieces(Y)):
   z=v.astype(float).T@w0.astype(float);assert np.isfinite(z).all() and np.all(z==np.rint(z)) and np.max(np.abs(z),initial=0)<=L*(base-1)**2
   out+=z.astype(np.int64).astype(object)*base**(i+j)
 return out
D=len(keys);pg={m:np.flatnonzero(np.array(ph)==m)for m in (-1,0,1)};rg={m:np.flatnonzero(ch==m)for m in (-1,0,1)}
def proj(f,shift):
 O=np.zeros((D,D),object)
 for m,I in pg.items():
  j=m+shift
  if j not in pg:continue
  J=pg[j];Q=f(AR[:,I]);assert not np.any(Q[ch!=j])
  O[np.ix_(J,I)]=dot(A[np.ix_(rg[j],J)],Q[rg[j]])
 return O
def fm(v):return fmpz_mat(v.shape[0],v.shape[1],[int(x)for x in v.flat])
G=proj(lambda x:x,0);HH=proj(localH,0);opm={(i,t):proj(lambda v:op(v,i,t),1 if t=='P' else -1 if t=='M' else 0)for i in ext for t in 'ZPM'}
assert np.array_equal(G,G.T) and np.array_equal(HH,HH.T)
for i in ext:
 assert np.array_equal(opm[i,'P'].T,opm[15-i,'M']) and np.array_equal(opm[i,'Z'].T,opm[15-i,'Z'])
print('independent exact mixed G/H/P matrices ready',flush=True)
qs=w['q'];T=[]
for i,t in enumerate(w['tensors']):
 v=gzip.decompress(base64.b64decode(t['data']));assert hashlib.sha256(v).hexdigest()==t['sha256']
 T.append(np.frombuffer(v,dtype='<i4').reshape(t['shape']).astype(object))
opp=[keys.index((i,{'P':'M','M':'P'}.get(t,t),j))for i,t,j in keys];sig=np.array([-1 if t=='Z'else 1 for i,t,j in keys],dtype=np.int64)
assert np.array_equal(A[::-1],A[:,opp]*sig)
TF=[v[:,opp,:]*sig[None,:,None]for v in T]
# REVERSE the entire chain traversal. Bra reversed/transposed, ket R-reversed twice => original.
Tbra=[v.transpose(2,1,0)for v in reversed(T)];qbra=[[-m for m in v]for v in reversed(qs)]
# Reverse actual cross bond endpoints, independent term construction; each local operator at original site within original bra block.
terms=[]
for i,j,u,v,W in cross:
 for s,t,f in [('Z','Z',1),('P','M',2),('M','P',2)]:
  terms.append((B-1-j,B-1-i,fm(opm[v,t]*W*f),fm(opm[u,s])))
metric=fm(G);H0=fm(HH)
cuts=[(['s']if k==0 else ['e']if k==B else ['s','e']+[t for t,(i,j,*_)in enumerate(terms)if i<k<=j])for k in range(B+1)]
mpo=[]
for k in range(B):
 left={v:i for i,v in enumerate(cuts[k])};right={v:i for i,v in enumerate(cuts[k+1])};ops=[]
 if 's'in left and 's'in right:ops.append((left['s'],right['s'],metric))
 if 'e'in left and 'e'in right:ops.append((left['e'],right['e'],metric))
 ops.append((left['s'],right['e'],H0))
 for r,(i,j,x,y)in enumerate(terms):
  if k==i:ops.append((left['s'],right[r],x))
  elif k==j:ops.append((left[r],right['e'],y))
  elif i<k<j:ops.append((left[r],right[r],metric))
 mpo.append((len(left),len(right),ops))
nr,hr=charge_sparse(Tbra,T,qbra,qs,ph,mpo,metric,lambda k,n:print('REVERSE R',k,n,flush=True))
qf=[[-m for m in v]for v in qs];nrf,hrf=charge_sparse(Tbra,TF,qbra,qf,ph,mpo,metric,lambda k,n:print('REVERSE RF',k,n,flush=True))
print('FINAL',json.dumps({'norm_rot':str(nr),'H_rot':str(hr),'norm_rotflip':str(nrf),'H_rotflip':str(hrf)}),flush=True)
