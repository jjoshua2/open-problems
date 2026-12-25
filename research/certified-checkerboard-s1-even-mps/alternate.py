import os,sys,time,hashlib,json,gzip,base64,itertools
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from pathlib import Path
from fractions import Fraction as F
from math import ceil
from flint import fmpz_mat
p=Path(sys.argv[1] if len(sys.argv)>1 else 'qmbl_checkerboard_s1_even_frozen');t0=time.perf_counter()
w=json.loads((p/'selected_integer.json').read_text());base=json.loads((p/'checkerboard_S1_2x6.json').read_text())
official=(p/'official.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(official)).encode()+b'\0'+official).hexdigest()=='b619bb83ff09dbea46552ccc28da0336684da25c'
assert json.loads(official)['instance_id']=='Heisenberg/checkerboard_inf_S1'
nx,ny=w['nx'],w['ny'];coords=list(map(tuple,w['coords']));B=len(coords);assert set(coords)==set(itertools.product(range(nx),range(ny)))and B==nx*ny==20
# Physical axial bonds and diagonals of odd squares, no dependence on author's tetra list or seam list.
def graph(L,M):
 e=set()
 for x,y in itertools.product(range(L),range(M)):
  for dx,dy in [(1,0),(0,1)]:e.add(tuple(sorted(((x,y),((x+dx)%L,(y+dy)%M)))))
  if(x+y)%2:
   e.add(tuple(sorted(((x,y),((x+1)%L,(y+1)%M)))))
   e.add(tuple(sorted((((x+1)%L,y),(x,(y+1)%M)))))
 assert len(e)==3*L*M
 return e
L,M=2*nx,6*ny;G0=graph(3*L,3*M);local={(2*x+i,6*y+j):(k,6*i+j)for k,(x,y)in enumerate(coords)for i,j in itertools.product(range(2),range(6))}
assert len(local)==12*B
internal=[];seam=[]
for a,b in G0:
 if a not in local or b not in local:continue
 k,i=local[a];l,j=local[b]
 if k==l:internal.append((k,min(i,j),max(i,j)))
 elif k<l:seam.append((k,l,i,j))
 else:seam.append((l,k,j,i))
edges=sorted((i,j)for k,i,j in internal if k==0);assert edges==sorted(map(tuple,base['bonds']))
assert sorted(internal)==sorted((k,i,j)for k in range(B)for i,j in edges)
assert len(internal)+len(seam)==656 and 36*B-656==64
from collections import Counter
assert set(Counter(s for e in G0 for s in e).values())=={6}
ownership=lambda s:(s[0]//L,s[1]//M)
assert set(Counter(ownership(a)for a,b in G0 if ownership(a)==ownership(b)).values())=={656}
print('geometry PASS 240,656,64',flush=True)
# Little-endian digits and direct gather ladder. Source q lex reversed into little endian.
d=3**12;pw=3**np.arange(12,dtype=np.int64);words=np.arange(d,dtype=np.int64);digits=(words[:,None]//pw)%3-1;mag=digits.sum(1)
s0=words[mag==0];order=np.argsort((digits[s0]+1)@pw[::-1])
q=np.zeros(d,dtype=np.int64);q[s0[order]]=np.array(base['q'],dtype=np.int64);assert np.array_equal(q,q[::-1])
def ma(x):return int(np.max(abs(x),initial=0))
from functools import lru_cache
@lru_cache(None)
def ladder(i,step):
 a=words[abs(digits[:,i]+step)<=1];return a,a+step*pw[i]
def op(a,i,t):
 if t=='Z':return a*digits[:,i]
 x,y=ladder(i,1 if t=='P'else -1);r=np.zeros_like(a);r[y]=a[x];return r
def H(a):
 assert ma(a)*60<2**62
 r=a*sum(digits[:,i]*digits[:,j]for i,j in edges)
 for i,j in edges:
  for s in (-1,1):
   # gather destination instead of scattering source
   dst=words[(abs(digits[:,i]-s)<=1)&(abs(digits[:,j]+s)<=1)]
   r[dst]+=a[dst-s*(pw[i]-pw[j])]
 return r
keys=list(map(tuple,w['keys']));assert len(keys)==139 and len(set(keys))==139
ph=[1 if t=='P'else -1 if t=='M'else 0 for i,t,r in keys]
flip=[keys.index((i,{'P':'M','M':'P'}.get(t,t),r))for i,t,r in keys];sig=np.array([-1 if t=='Z'else 1 for i,t,r in keys],dtype=object)
A=[]
for i,t,r in keys:
 if t=='I':a=q
 elif t.startswith('D'):
  j=int(t[1:]);a=op(op(q,i,'Z'),j,'Z')+op(op(q,i,'P'),j,'M')+op(op(q,i,'M'),j,'P')
 else:a=op(q,i,t)
 if r:a=H(a)+18*a
 A.append(a)
A=np.stack(A,axis=1);assert np.array_equal(A[::-1],A[:,flip]*sig.astype(np.int64))
for j,m in enumerate(ph):assert np.all(A[mag!=m,j]==0)
# Signed 15-bit limbs with exact binary64 dot and absolute partial sum bound; alternate from author 16-bit.
D=1<<15
def dot(a,b):
 assert a.dtype==b.dtype==np.int64 and a.shape[0]*(D-1)**2<2**53 and max(ma(a),ma(b))<2**62
 def limbs(x):
  s=np.sign(x);x=abs(x);r=[]
  while np.any(x):r.append((s*(x%D)).astype(float));x//=D
  return r
 z=np.zeros((a.shape[1],b.shape[1]),dtype=object)
 for i,x in enumerate(limbs(a)):
  for j,y in enumerate(limbs(b)):
   k=x.T@y;assert np.all(k==np.rint(k)) and np.isfinite(k).all();z+=k.astype(np.int64).astype(object)*D**(i+j)
 return z
pg={m:np.flatnonzero(np.array(ph)==m)for m in (-1,0,1)}
rows={m:words[mag==m]for m in (-1,0,1)}
G=np.zeros((len(keys),len(keys)),dtype=object);K=G.copy()
for m,g in pg.items():
 a=A[np.ix_(rows[m],g)];G[np.ix_(g,g)]=dot(a,a)
 b=np.stack([H(A[:,j])[rows[m]]for j in g],1);K[np.ix_(g,g)]=dot(a,b)
print('local Gram and H',time.perf_counter()-t0,flush=True)
P={}
for site in sorted({i for a,b,i,j in seam}|{j for a,b,i,j in seam}):
 for t,dm in [('Z',0),('P',1),('M',-1)]:
  Z=np.zeros_like(G)
  for m,g in pg.items():
   if m+dm not in pg:continue
   gg=pg[m+dm];rr=rows[m]
   if dm==0:Z[np.ix_(gg,g)]=dot(A[np.ix_(rr,gg)],A[np.ix_(rr,g)]*digits[rr,site,None])
   else:
    rr=rr[abs(digits[rr,site]+dm)<=1]
    Z[np.ix_(gg,g)]=dot(A[np.ix_(rr+dm*pw[site],gg)],A[np.ix_(rr,g)])
  P[site,t]=Z
 print('local P',site,flush=True)
assert np.array_equal(G,G.T)and np.array_equal(K,K.T)
for i in {i for i,t in P}:assert np.array_equal(P[i,'P'],P[i,'M'].T)
# Compare all exact projected matrices to frozen author cache, if present, not used in own calculation.
import pickle
if len(sys.argv)>2:
 ak,ag,ah,ap,af=pickle.load(open(sys.argv[2],'rb'));assert ak==keys and np.array_equal(ag,G)and np.array_equal(ah,K)and af==flip
 assert all(np.array_equal(ap[k],P[k])for k in P)
 print('all exact local matrices alternate match',flush=True)
# Direct independent MPO grouped by literal complete bipartite seams, discovered from graph.
sg={}
for a,b,i,j in seam:sg.setdefault((a,b),set()).add((i,j))
terms=[]
mat=lambda a:fmpz_mat(a.shape[0],a.shape[1],[int(v) for v in a.flat])
for (a,b),pairs in sg.items():
 while pairs:
  i,j=min(pairs);I={x for x,y in pairs if y==j};J={y for x,y in pairs if x==i}
  block={(x,y)for x in I for y in J};assert block<=pairs;pairs-=block
  for t,u in [('Z','Z'),('P','M'),('M','P')]:terms.append((a,b,mat(sum(P[x,t]for x in I)),mat(sum(P[y,u]for y in J))))
g=mat(G);h=mat(K)
cuts=[(['s']if k==0 else ['e']if k==B else ['s','e']+[j for j,(a,b,*_)in enumerate(terms)if a<k<=b])for k in range(B+1)];mp=[]
for k in range(B):
 a={t:i for i,t in enumerate(cuts[k])};b={t:i for i,t in enumerate(cuts[k+1])};z=[]
 if 's'in a and 's'in b:z.append((a['s'],b['s'],g))
 if 'e'in a and 'e'in b:z.append((a['e'],b['e'],g))
 z.append((a['s'],b['e'],h))
 for j,(l,r,V,W)in enumerate(terms):
  if k==l:z.append((a['s'],b[j],V))
  elif k==r:z.append((a[j],b['e'],W))
  elif l<k<r:z.append((a[j],b[j],g))
 mp.append((len(a),len(b),z))
qs=w['q'];assert qs[0]==qs[-1]==[0];T=[];TF=[]
for i,t in enumerate(w['tensors']):
 raw=gzip.decompress(base64.b64decode(t['data'],validate=True));assert hashlib.sha256(raw).hexdigest()==t['sha256']
 x=np.frombuffer(raw,dtype='<i4').reshape(t['shape']).astype(object);assert x.shape==(len(qs[i]),len(keys),len(qs[i+1]))
 for a,j,b in zip(*np.nonzero(x)):assert qs[i][a]+ph[j]==qs[i+1][b]
 T.append(x);TF.append(x[:,flip,:]*sig[None,:,None])
# Reverse order and negate charges to retain convention; publish exact reverse contraction. 
sys.path.insert(0,str(p));from exact_transfer import charge_sparse
def rev(x,q):return [a.transpose(2,1,0)for a in x[::-1]],[[-m for m in r]for r in q[::-1]]
T,qr=rev(T,qs);TF,qf=rev(TF,[[-m for m in r]for r in qs])
mp=[(r,l,[(b,a,O)for a,b,O in z])for l,r,z in mp[::-1]]
n0,h0=charge_sparse(T,T,qr,qr,ph,mp,g,lambda k,n:print('REV SELF',k,n,flush=True))
n1,h1=charge_sparse(T,TF,qr,qf,ph,mp,g,lambda k,n:print('REV FLIP',k,n,flush=True))
assert n0+n1>0;e=F(h0+h1,240*(n0+n1));u=F(ceil(e*10**9),10**9)
print('FINAL',json.dumps(dict(norm_self=str(n0),H_self=str(h0),norm_cross=str(n1),H_cross=str(h1),rayleigh=str(e),upper=str(u),raw4=str(4*u),seconds=time.perf_counter()-t0)),flush=True)
