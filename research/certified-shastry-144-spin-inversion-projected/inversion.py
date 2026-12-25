import os,sys,time,json,hashlib,gzip,base64
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from flint import fmpz_mat
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from itertools import product,combinations
from local import N,D,words,pw,digits,charges,sites,edges,ext,getkeys,charge,raw,H,apply,weight
from exact_transfer import dense,charge_sparse
from graph import build
assert __debug__
t0=time.perf_counter();P0=Path.cwd()
official=(P0/'official.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(official)).encode()+b'\0'+official).hexdigest()=='6dc875bb3d279a01321a5e9286b4d948d1b23cf8'
assert json.loads(official)['instance_id']=='ShastrySutherland/square_inf_J0.8_Jd1'
q=np.load(P0/'seed_q.npy',allow_pickle=False);assert q.dtype==np.int64 and np.array_equal(q,q[::-1]) and np.all(q[charges!=0]==0)
assert hashlib.sha256((P0/'seed_q.npy').read_bytes()).hexdigest()=='08740b361090ec03c623c1a2969dba6a8fb878f2861cabc3f51c7db307ade699'
def maxabs(x):return int(np.max(abs(x),initial=0))
assert maxabs(q)*(3*sum(w for _,_,w in edges)+130)*5<2**62
assert hashlib.sha256(Path('selected_integer.json').read_bytes()).hexdigest()=='dcab064a2de69fb9aea4d455de71e77c10f0a6ebb02270daec9e06b949e7b110'
w=json.load(open('selected_integer.json'));g=w['graph'];nx,ny=g['shape'];coords=list(map(tuple,g['coords']));B=len(coords);assert set(coords)==set(product(range(nx),range(ny))) and B==nx*ny
# Independently enumerate physical site pairs using exact dimer partner and dashed seam counts.
all_sites=[(4*x+i,4*y+j)for x,y in coords for i,j in sites];assert len(set(all_sites))==16*B
loc={p:(k,i)for k,(x,y) in enumerate(coords) for i,(a,b) in enumerate(sites) for p in [(4*x+a,4*y+b)]}
assert set(all_sites)==set(loc)==set(product(range(4*nx),range(1,4*ny+1)))
base_edges=[];extra_edges=[]
for a,b in combinations(sorted(loc),2):
 W=weight(a,b)
 if not W:continue
 i,u=loc[a];j,v=loc[b]
 if i==j:base_edges.append((i,min(u,v),max(u,v),W))
 elif i<j:extra_edges.append((i,j,u,v,W))
 else:extra_edges.append((j,i,v,u,W))
assert sorted(base_edges)==sorted((k,i,j,v)for k in range(B)for i,j,v in edges)
assert sorted(extra_edges)==sorted(map(tuple,g['links']))
assert len(base_edges)+len(extra_edges)==g['internal_bonds'] and g['crossing_bonds']==40*B-g['internal_bonds']
print('GEOMETRY',nx,ny,16*B,'spins',g['internal_bonds'],'internal',g['crossing_bonds'],'crossing allocated',flush=True)
keys=list(map(tuple,w['keys']));assert keys==getkeys('F');ph=[charge(t)for i,t,j in keys];d=len(keys)
A=raw(q,keys);assert A.dtype==np.int64 and maxabs(A)*3*sum(v for _,_,v in edges)<2**62
opps=[keys.index((i,{'P':'M','M':'P'}.get(t,t),j))for i,t,j in keys];sig=np.array([-1 if t=='Z'else 1 for i,t,j in keys],dtype=np.int64)
assert np.array_equal(A[::-1],A[:,opps]*sig)
for j,m in enumerate(ph):assert np.all(A[charges!=m,j]==0)
# Every dot sum is exact binary64 integer chunk arithmetic, no tolerance reliance.
base=2**(20 if os.getenv('INTEGER_ONLY')else 16)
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
word=np.arange(65536,dtype=np.int64);rot=np.zeros_like(word)
for i in range(16):rot|=((word>>i)&1)<<(15-i)
assert np.array_equal(rot[rot],word) and np.array_equal(charges[rot],charges)
AR=A[rot,:];assert np.array_equal(AR[::-1],AR[:,opps]*sig)
# Exact 180-degree full tile invariance in both bond classes and no arbitrary seed invariance assumption.
whole={frozenset((a,b)):weight(a,b) for a,b in combinations(sorted(loc),2) if weight(a,b)}
turn=lambda p:(4*nx-1-p[0],4*ny+1-p[1])
for e,W in whole.items():
 a,b=sorted(map(turn,e));assert weight(a,b)==W
assert set(map(turn,loc))==set(loc)
# Reversal map on local orbit columns preserves physical charge; mixed gram uses rotated ket actual columns.
def proj(func,shift):
 M=np.zeros((d,d),dtype=object)
 for m,ii in pg.items():
  j=m+shift
  if j not in pg:continue
  jj=pg[j];rr=rows[j];v=func(AR[:,ii])
  assert np.all(v[charges!=j]==0)
  M[np.ix_(jj,ii)]=dot(A[np.ix_(rr,jj)],v[rr,:])
 return M
G=proj(lambda a:a,0);H0=proj(H,0);P={(i,t):proj(lambda a:apply(a,i,t),charge(t))for i in ext for t in 'ZPM'}
assert np.array_equal(G,G.T)and np.array_equal(H0,H0.T)
for i in ext:
 assert np.array_equal(P[i,'P'].T,P[15-i,'M']) and np.array_equal(P[i,'Z'].T,P[15-i,'Z'])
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
terms=[]
for i,j,u,v,W in g['links']:
 for t,tt,f in [('Z','Z',1),('P','M',2),('M','P',2)]:terms.append((i,j,mat(P[u,t]*W*f),mat(P[v,tt])))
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
TR=[x.transpose(2,1,0)for x in reversed(T)]
TFR=[x.transpose(2,1,0)for x in reversed(TF)]
qr=[[-m for m in z]for z in reversed(qs)];qfr=list(reversed(qs))
nr,hr=charge_sparse(T,TR,qs,qr,ph,mpo,G,lambda k,n:print('ROT',k,n,flush=True));t1=time.perf_counter()
nfr,hfr=charge_sparse(T,TFR,qs,qfr,ph,mpo,G,lambda k,n:print('ROTFLIP',k,n,flush=True));t2=time.perf_counter()
assert hashlib.sha256(Path('result.json').read_bytes()).hexdigest()=='bc88a031fa9dbad8c3fe9c8b2b3578f8387011629760c002483af9e9179a3bd8'
prior=json.load(open('result.json'));assert prior['N']==144 and prior['internal']==324 and prior['crossing']==36
n0,h0,nf,hf=[int(prior[k])for k in ('norm_self','H_self','norm_cross','H_cross')]
norm=n0+nf+nr+nfr;en=h0+hf+hr+hfr;assert norm>0
E=F(en,20*16*B*norm);U=F(ceil(E*10**9),10**9)
assert U<F(prior['physical_upper'])
out=dict(norm_rot=str(nr),H_rot=str(hr),norm_rotflip=str(nfr),H_rotflip=str(hfr),norm_projected=str(norm),H_projected=str(en),physical_upper=str(U),raw_upper=str(4*U),exact_energy=str(E),prior_upper=prior['physical_upper'],N=16*B,internal=g['internal_bonds'],crossing=g['crossing_bonds'],seconds=t2-t0)
print('FINAL',json.dumps(out),flush=True)
