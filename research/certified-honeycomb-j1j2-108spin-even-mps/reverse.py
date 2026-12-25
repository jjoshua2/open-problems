import os,sys,time,json,hashlib,gzip,base64
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from flint import fmpz_mat
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from itertools import product,combinations
# Alternate destination gather spin matrix and direct shift geometry.
from itertools import product,combinations
import numpy as np
R=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)]
C=[(0,0),(1,1),(2,-1)]
sites=sorted((x+i,y+j,s)for x,y,s in R for i,j in C);N=len(sites);D=1<<N
def typ2(a,b):
 x,y,s=a;i,j,t=b
 if s==t:return 2 if (i-x,j-y)in ((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1))else 0
 if s:x,y,s,i,j,t=i,j,t,x,y,s
 return 1 if (i-x,j-y)in ((0,0),(-1,0),(0,-1))else 0
DEN=10;NUM=3;HS=40
edges=[(i,j,DEN if typ2(a,b)==1 else NUM)for (i,a),(j,b)in combinations(enumerate(sites),2)if typ2(a,b)]
ext=[i for i in range(N)];assert len(edges)==51
words=np.arange(D,dtype=np.int64);pw=2**np.arange(N,dtype=np.int64);digits=((words[:,None]>>np.arange(N))&1);charges=digits.sum(axis=1)-N//2
def apply(V,i,t):
 mask=1<<i
 if t=='Z':return V*(2*((words>>i)&1)-1).reshape((D,)+(1,)*(V.ndim-1))
 yes=((words&mask)!=0)==(t=='P')
 R=np.zeros_like(V);R[yes]=V[words[yes]^mask];return R
def corr(V,i,j):
 s=2*(((words>>i)^(words>>j))&1)
 R=V*(1-s).reshape((D,)+(1,)*(V.ndim-1));m=s!=0
 R[m]+=2*V[words[m]^(1<<i)^(1<<j)]
 return R
def H(V):
 R=np.zeros_like(V)
 for i,j,w in edges:R+=w*corr(V,i,j)
 return R
def raw(q,keys):
 rr=[]
 for i,t,j in keys:
  if t=='I':v=q.copy()
  elif t=='C':v=corr(q,i,j)
  else:
   v=apply(q,i,t)
   if j:v=H(v)+300*v
  rr.append(v)
 return np.column_stack(rr)
def getkeys(mode):
 assert mode=='F'
 return [(0,'I',0)]+[(i,t,k)for i in ext for t in 'ZPM' for k in (0,1)]+[(i,'C',j)for i,j,w in edges]
def charge(t):return {'I':0,'C':0,'Z':0,'P':1,'M':-1}[t]

from geom import build,typ
from exact_transfer import dense,charge_sparse
assert __debug__
t0=time.perf_counter();P0=Path.cwd()
official=(P0/'honeycomb_inf_0.3.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(official)).encode()+b'\0'+official).hexdigest()=='524e3e9aba878c185524684cb2a5eb4c4ab883e7'
assert json.loads(official)['instance_id']=='J1J2/honeycomb_inf_0.3'
q=np.load(P0/'seed_q.npy',allow_pickle=False);assert q.dtype==np.int64 and np.array_equal(q,-q[::-1]) and np.all(q[charges!=0]==0)
source=np.load(P0/'upper_3_10.npy',allow_pickle=False);assert hashlib.sha256((P0/'upper_3_10.npy').read_bytes()).hexdigest()=='8435cd42fa02ede3c89fcfb9012647b25c7c2c847dc8658801731b21de10409c'
Q=np.zeros(D,dtype=np.int64)
for c,v in zip(combinations(range(N),N//2),source):Q[sum(1<<i for i in c)]=v
assert np.array_equal(q,Q) and len(source)==len(list(combinations(range(N),N//2)))
def maxabs(x):return int(np.max(abs(x),initial=0))
assert maxabs(q)*(3*sum(w for _,_,w in edges)+300)*5<2**62
w=json.load(open(sys.argv[1]));g=w['graph'];nx,ny=g['shape'];coords=list(map(tuple,g['coords']));B=len(coords);assert set(coords)==set(product(range(nx),range(ny))) and B==nx*ny
assert B%2==0
# Direct geometry reconstruction and translated partition checks.
gg=build(nx,ny)
assert json.loads(json.dumps(gg))==g
def nn(a,b):
 x,y,s=a;i,j,t=b
 if s==t:return False
 if s:a,b=b,a;x,y,s=a;i,j,t=b
 return (i-x,j-y) in ((0,0),(-1,0),(0,-1))
def nnn(a,b):
 x,y,s=a;i,j,t=b
 return s==t and (i-x,j-y) in ((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1))
def wt(a,b):return DEN if nn(a,b)else NUM if nnn(a,b)else 0
loc={(3*x+a,3*y+b,s):(k,i)for k,(x,y)in enumerate(coords)for i,(a,b,s)in enumerate(sites)}
assert len(loc)==N*B
base_edges=[];extra_edges=[]
for a,b in combinations(sorted(loc),2):
 W=wt(a,b)
 if not W:continue
 i,u=loc[a];j,v=loc[b]
 if i==j:base_edges.append((i,min(u,v),max(u,v),W))
 elif i<j:extra_edges.append((i,j,u,v,W))
 else:extra_edges.append((j,i,v,u,W))
assert sorted(base_edges)==sorted((k,i,j,v)for k in range(B)for i,j,v in edges)
assert sorted(extra_edges)==sorted((a,b,i,j,DEN if w==1 else NUM)for a,b,i,j,w in g['links'])
internal=len(base_edges)+len(extra_edges);crossing=9*N*B//2-internal
assert internal==sum(g['internal_counts'].values()) and crossing==sum(g['crossing_counts'].values())
print('GEOMETRY',nx,ny,N*B,'spins',internal,'internal',crossing,'crossing allocated',flush=True)
keys=list(map(tuple,w['keys']));assert keys==getkeys('F');ph=[charge(t)for i,t,j in keys];d=len(keys)
A=raw(q,keys);assert A.dtype==np.int64 and maxabs(A)*3*sum(v for _,_,v in edges)<2**62
opps=[keys.index((i,{'P':'M','M':'P'}.get(t,t),j))for i,t,j in keys];sig=np.array([-1 if t=='Z'else 1 for i,t,j in keys],dtype=np.int64)
assert np.array_equal(A[::-1],-A[:,opps]*sig) # odd local q, B even so global sign cancels
for j,m in enumerate(ph):assert np.all(A[charges!=m,j]==0)
# Every dot sum is exact binary64 integer chunk arithmetic, no tolerance reliance.
base=2**15
def dot(X,Y):
 assert X.dtype==Y.dtype==np.int64
 assert maxabs(X)<2**62 and maxabs(Y)<2**62
 L=X.shape[0];lim=2**(63 if os.getenv('INTEGER_ONLY')else 53)
 assert L*(base-1)**2<lim
 def split(V):
  a=abs(V);s=np.sign(V);out=[]
  while np.any(a):out.append((a%base)*s);a//=base
  return out
 R=np.zeros((X.shape[1],Y.shape[1]),dtype=object)
 for i,a in enumerate(split(X)):
  for j,b in enumerate(split(Y)):
   num=a.T@b if os.getenv('INTEGER_ONLY')else a.astype(float).T@b.astype(float)
   if not os.getenv('INTEGER_ONLY'):assert np.isfinite(num).all() and np.all(num==np.rint(num))
   num=num.astype(np.int64);assert maxabs(num)<=L*(base-1)**2
   R+=num.astype(object)*base**(i+j)
 return R
pg={m:np.flatnonzero(np.array(ph)==m)for m in (-1,0,1)};rows={m:np.flatnonzero(charges==m)for m in (-1,0,1)}
def proj(func,shift):
 M=np.zeros((d,d),dtype=object)
 for m,ii in pg.items():
  j=m+shift
  if j not in pg:continue
  jj=pg[j];rr=rows[j];v=func(A[:,ii])
  assert np.all(v[charges!=j]==0)
  M[np.ix_(jj,ii)]=dot(A[np.ix_(rr,jj)],v[rr,:])
 return M
G=proj(lambda a:a,0);H0=proj(H,0);P={(i,t):proj(lambda a:apply(a,i,t),charge(t))for i in ext for t in 'ZPM'}
assert np.array_equal(G,G.T)and np.array_equal(H0,H0.T)
for i in ext:assert np.array_equal(P[i,'P'],P[i,'M'].T)and np.array_equal(P[i,'Z'],P[i,'Z'].T)
cache=dict(G=G.tolist(),H=H0.tolist(),P=[(i,t,v.tolist())for (i,t),v in P.items()],keys=keys,pp=opps)

print('EXACT local matrices',d,'cols seconds',time.perf_counter()-t0,flush=True)
mat=lambda M:fmpz_mat(M.shape[0],M.shape[1],[int(x)for x in M.flat])
G,H0=mat(G),mat(H0)
qs=w['q'];assert qs[0]==qs[-1]==[0] and len(qs)==B+1
T=[];TF=[]
for k,tw in enumerate(w['tensors']):
 shape=tuple(tw['shape']);assert shape==(len(qs[k]),d,len(qs[k+1]))
 assert tw['encoding']=='gzip-i4-le'
 a=gzip.decompress(base64.b64decode(tw['data'],validate=True));assert hashlib.sha256(a).hexdigest()==tw['sha256'] and len(a)==4*np.prod(shape)
 X=np.frombuffer(a,dtype='<i4').reshape(shape).astype(object)
 for l,j,r in zip(*np.nonzero(X)):assert qs[k][l]+ph[j]==qs[k+1][r]
 T.append(X);TF.append(X[:,opps,:]*sig[None,:,None])
groups={}
for i,j,u,v,w in g['links']:
 W=DEN if w==1 else NUM
 for t,tt,f in [('Z','Z',1),('P','M',2),('M','P',2)]:
  k=(i,j,u,t);groups[k]=groups.get(k,0)+P[v,tt]*W*f
terms=[(i,j,mat(P[u,t]),mat(V))for (i,j,u,t),V in groups.items()]
cuts=[(['s']if k==0 else ['e']if k==B else ['s','e']+[j for j,(l,r,*_)in enumerate(terms)if l<k<=r])for k in range(B+1)]
mpo=[]
for k in range(B):
 a={x:i for i,x in enumerate(cuts[k])};b={x:i for i,x in enumerate(cuts[k+1])};W=[]
 if 's'in a and 's'in b:W.append((a['s'],b['s'],G))
 if 'e'in a and 'e'in b:W.append((a['e'],b['e'],G))
 W.append((a['s'],b['e'],H0))
 for j,(l,r,V,U)in enumerate(terms):
  if k==l:W.append((a['s'],b[j],V))
  elif k==r:W.append((a[j],b['e'],U))
  elif l<k<r:W.append((a[j],b[j],G))
 mpo.append((len(a),len(b),W))
ts=time.perf_counter()
Tr=[X.transpose(2,1,0)for X in reversed(T)]
TFr=[X.transpose(2,1,0)for X in reversed(TF)]
qr=[[-m for m in q1]for q1 in reversed(qs)]
qfr=[[-m for m in q1]for q1 in qr]
mpor=[(dr,dl,[(r,l,O)for l,r,O in W])for dl,dr,W in reversed(mpo)]
n0,h0=charge_sparse(Tr,Tr,qr,qr,ph,mpor,G,lambda k,n:print('REVERSE SELF',k,n,flush=True));t1=time.perf_counter()
n1,h1=charge_sparse(Tr,TFr,qr,qfr,ph,mpor,G,lambda k,n:print('REVERSE FLIP',k,n,flush=True));t2=time.perf_counter()
norm=n0+n1;en=h0+h1;assert norm>0
E=F(en,HS*N*B*norm);U=F(ceil(E*10**9),10**9)
out=dict(norm_self=str(n0),H_self=str(h0),norm_cross=str(n1),H_cross=str(h1),physical_upper=str(U),raw_upper=str(4*U),N=N*B,internal=internal,crossing=crossing,self_s=t1-ts,flip_s=t2-t1,global_s=t2-ts,cold_s=t2-t0)
print('EXACT U',str(U),float(U),'prior',-.416295983,flush=True)
print('FINAL',json.dumps(out),flush=True)
ref=json.load(open('../qmbl_honeycomb_j1j2_mps_receipt/result.json'));assert all(out[k]==ref[k] for k in ('norm_self','H_self','norm_cross','H_cross','physical_upper','raw_upper','N','internal','crossing'));print('PASS all four exact giant ints match forward')
