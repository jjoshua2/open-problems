import os,sys,time,json,hashlib,gzip,base64
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from flint import fmpz_mat
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from itertools import product,combinations
from local import N,D,words,pw,digits,charges,sites,edges,ext,getkeys,charge,raw,H,apply,DEN,NUM,HS
from geom import build,typ
from exact_transfer import dense,charge_sparse
assert __debug__
t0=time.perf_counter();P0=Path.cwd()
official=(P0/'official.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(official)).encode()+b'\0'+official).hexdigest()=='4c42793916f3643352178eb4e6bbca2c595fa1b7'
assert json.loads(official)['instance_id']=='J1J2/square_64_P_0.55'
q=np.load(P0/'seed_q.npy',allow_pickle=False);assert q.dtype==np.int64 and np.array_equal(q,q[::-1]) and np.all(q[charges!=0]==0)
assert hashlib.sha256(q.astype('<i8').tobytes()).hexdigest()=="068a5a5c5a8f7d624d6e3ca82ad078b413bad2af3ceefe197be81f553653d094"
def maxabs(x):return int(np.max(abs(x),initial=0))
assert maxabs(q)*(3*sum(w for _,_,w in edges)+300)*5<2**62
w=json.load(open(sys.argv[1]));g=w['graph'];nx,ny=g['shape'];coords=list(map(tuple,g['coords']));B=len(coords);assert set(coords)==set(product(range(nx),range(ny))) and B==nx*ny
assert B%2==0
# Direct geometry reconstruction and translated partition checks.
gg=build(nx,ny)
assert json.loads(json.dumps(gg))==g
# Independent pairwise periodic nearest-distance geometry.
loc={(4*x+a,4*y+b):(k,i)for k,(x,y)in enumerate(coords)for i,(a,b)in enumerate(sites)}
assert len(loc)==64
base_edges=[];extra_edges=[]
for (x,y),(u,v) in combinations(sorted(loc),2):
 dx=min((x-u)%8,(u-x)%8);dy=min((y-v)%8,(v-y)%8)
 W=DEN if dx+dy==1 else NUM if dx==dy==1 else 0
 if not W:continue
 i,a=loc[x,y];j,b=loc[u,v]
 if i==j:base_edges.append((i,min(a,b),max(a,b),W))
 elif i<j:extra_edges.append((i,j,a,b,W))
 else:extra_edges.append((j,i,b,a,W))
assert sorted(base_edges)==sorted((k,i,j,v)for k in range(B)for i,j,v in edges)
assert sorted(extra_edges)==sorted((a,b,i,j,DEN if w==1 else NUM)for a,b,i,j,w in g['links'])
internal=len(base_edges)+len(extra_edges);crossing=0
assert internal==sum(g['internal_counts'].values())==256 and len(extra_edges)==88
print('GEOMETRY',N*B,'spins',internal,'periodic bonds,',len(extra_edges),'seam bonds',flush=True)
# Independent destination-gather local columns and unweighted Hamiltonians.
def gather(V,i,t):
 bit=((words>>i)&1).astype(bool)
 shape=(D,)+(1,)*(V.ndim-1)
 if t=='Z':return V*np.where(bit,1,-1).reshape(shape)
 dest=bit if t=='P' else ~bit
 out=np.zeros_like(V);out[dest]=V[words[dest]^(1<<i)]
 return out
def pair(V,i,j):
 same=(((words>>i)^(words>>j))&1)==0
 shape=(D,)+(1,)*(V.ndim-1)
 out=V*np.where(same,1,-1).reshape(shape)
 out[~same]+=2*V[words[~same]^(1<<i)^(1<<j)]
 return out
# independent local coordinate geometry and full pair action
e1=[(i,j)for i,j in combinations(range(N),2)if sum(abs(sites[i][a]-sites[j][a])for a in range(2))==1]
e2=[(i,j)for i,j in combinations(range(N),2)if all(abs(sites[i][a]-sites[j][a])==1 for a in range(2))]
assert len(e1)==24 and len(e2)==18
def hk(V,ee):
 out=np.zeros_like(V)
 for i,j in ee:out+=pair(V,i,j)
 return out
def hcombo(V):return 20*hk(V,e1)+11*hk(V,e2)
keys=list(map(tuple,w['keys']));assert keys==[(0,'I',0)]+[(i,t,k)for i in ext for t in 'ZPM'for k in (0,1)]+[(i,'C',j)for i,j in combinations(ext,2)]
ph=[charge(t)for i,t,j in keys];d=len(keys)
cols=[]
for i,t,j in keys:
 if t=='I':v=q
 elif t=='C':v=pair(q,i,j)
 else:
  v=gather(q,i,t)
  if j:v=hcombo(v)+300*v
 cols.append(v)
A=np.column_stack(cols);assert np.array_equal(A,raw(q,keys))
assert A.dtype==np.int64 and maxabs(A)*3*sum(v for _,_,v in edges)<2**62
opps=[keys.index((i,{'P':'M','M':'P'}.get(t,t),j))for i,t,j in keys];sig=np.array([-1 if t=='Z'else 1 for i,t,j in keys],dtype=np.int64)
assert np.array_equal(A[::-1],A[:,opps]*sig)
for j,m in enumerate(ph):assert np.all(A[charges!=m,j]==0)
base=2**20
def dot(X,Y):
 assert X.dtype==Y.dtype==np.int64
 assert maxabs(X)<2**62 and maxabs(Y)<2**62
 L=X.shape[0];lim=2**63
 assert L*(base-1)**2<lim
 def split(V):
  a=abs(V);s=np.sign(V);out=[]
  while np.any(a):out.append((a%base)*s);a//=base
  return out
 R=np.zeros((X.shape[1],Y.shape[1]),dtype=object)
 for i,a in enumerate(split(X)):
  for j,b in enumerate(split(Y)):
   num=a.T@b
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

G=proj(lambda a:a,0);H1=proj(lambda a:hk(a,e1),0);H2=proj(lambda a:hk(a,e2),0);P={(i,t):proj(lambda a:gather(a,i,t),charge(t))for i in ext for t in 'ZPM'}
assert np.array_equal(G,G.T)and np.array_equal(H1,H1.T)and np.array_equal(H2,H2.T)
for i in ext:assert np.array_equal(P[i,'P'],P[i,'M'].T)and np.array_equal(P[i,'Z'],P[i,'Z'].T)
mat=lambda M:fmpz_mat(M.shape[0],M.shape[1],[int(x)for x in M.flat])
G,H1,H2=mat(G),mat(H1),mat(H2)
print("alternate integer gather local complete",time.perf_counter()-t0,flush=True)
qs=w['q'];assert qs[0]==qs[-1]==[0] and len(qs)==B+1
T=[];TF=[]
for k,tw in enumerate(w['tensors']):
 shape=tuple(tw['shape']);assert shape==(len(qs[k]),d,len(qs[k+1]))
 assert tw['encoding']=='gzip-i4-le'
 a=gzip.decompress(base64.b64decode(tw['data'],validate=True));assert hashlib.sha256(a).hexdigest()==tw['sha256'] and len(a)==4*np.prod(shape)
 X=np.frombuffer(a,dtype='<i4').reshape(shape).astype(object)
 for l,j,r in zip(*np.nonzero(X)):assert qs[k][l]+ph[j]==qs[k+1][r]
 T.append(X);TF.append(X[:,opps,:]*sig[None,:,None])
# Independent bond list from pairwise toroidal distance; build MPO in reversed order.
oldA=json.load(open('result.json'));oldB=json.load(open('result_diag.json'))
qr=[[-x for x in t]for t in qs[::-1]]
TR=[a.transpose(2,1,0)for a in T[::-1]];FR=[a.transpose(2,1,0)for a in TF[::-1]]
for selected,H0 in [(DEN,H1),(NUM,H2)]:
 groups={}
 for a,b,i,j,W in extra_edges:
  if W!=selected:continue
  # reverse order by mapping b to B−1−b and a to B−1−a; swap site labels
  for t,tt,f in [('Z','Z',1),('P','M',2),('M','P',2)]:
   k=(B-1-b,B-1-a,j,t);groups[k]=groups.get(k,0)+P[i,tt]*f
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
 n0,h0=charge_sparse(TR,TR,qr,qr,ph,mpo,G,lambda k,n:print('reverse self',selected,k,n,flush=True))
 n1,h1=charge_sparse(TR,FR,qr,[[-m for m in t]for t in qr],ph,mpo,G,lambda k,n:print('reverse flip',selected,k,n,flush=True))
 assert n0==int(oldA['norm_self'])==int(oldB['norm_self']) and n1==int(oldA['norm_cross'])==int(oldB['norm_cross'])
 for v,k in [(h0,'H_self'),(h1,'H_cross')]:
  if selected==NUM: assert v==int(oldB[k])
  else: assert DEN*v+NUM*int(oldB[k])==int(oldA[k])
 print('MATCH',selected,n0,h0,n1,h1,'elapsed',time.perf_counter()-t0,flush=True)
