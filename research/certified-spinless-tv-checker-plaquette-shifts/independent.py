import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from fractions import Fraction as F
from scipy.sparse import coo_matrix,diags
from itertools import product,combinations
from collections import Counter,defaultdict
from pathlib import Path
import sys,json,hashlib,time
assert __debug__
name=sys.argv[1]
w=json.load(open(name));V=F(w['V']);W=F(w['W']);assert w['q']==300000 and w['Q']==24 and w['alpha']==w['q']
# Alternate physical coordinate support cover via pairwise periodic NN distances; local patch transposed both orientations.
L=8
physical=list(product(range(L),repeat=2));NN=set()
for a,b in combinations(physical,2):
 dx=min((a[0]-b[0])%L,(b[0]-a[0])%L);dy=min((a[1]-b[1])%L,(b[1]-a[1])%L)
 if dx+dy==1:NN.add(tuple(sorted((a,b))))
assert len(NN)==128
def point(i):assert 0<=i<16;return(i%4,i//4)
cov=Counter();C=Counter()
for kind,h,z,v in w['coeff']:
 assert isinstance(v,int)and len(set(h+z))==len(h+z)
 ph=[point(i)for i in h];pz=[point(i)for i in z]
 if kind=='K':
  assert len(h)==2 and len(z)in (0,2) and sum(abs(a-b)for a,b in zip(*ph))==1
 elif kind=='Z':assert not h and len(z)in (2,4)
 else:raise AssertionError(kind)
 C[kind,tuple(sorted(h)),sum(1<<i for i in z)]+=v
 for x,y in physical:
  for t in (False,True):
   def tr(p):
    a,b=p[::-1]if t else p;return((a+x)%8,(b+y)%8)
   cov[kind,tuple(sorted(map(tr,ph))),tuple(sorted(map(tr,pz)))]+=v
expected={('K',p,()):4*w['Q']*w['alpha']for p in NN};expected.update({('Z',(),p):w['Q']*(V-W)*w['q']for p in NN})
DI=set()
for a,b in combinations(physical,2):
 dx=min((a[0]-b[0])%L,(b[0]-a[0])%L);dy=min((a[1]-b[1])%L,(b[1]-a[1])%L)
 if dx==dy==1:DI.add(tuple(sorted((a,b))))
pla={tuple(sorted(((x+dx)%8,(y+dy)%8)for dx,dy in product(range(2),repeat=2)))for x,y in physical}
assert len(DI)==128 and len(pla)==64
expected.update({('Z',(),p):w['Q']*W*w['q']/2 for p in DI|pla})
assert dict((k,a)for k,a in cov.items()if a)==dict((k,a)for k,a in expected.items()if a)
print('independent exact global support coefficients',len(cov),flush=True)
# Independent exact CAR: Jordan-Wigner sign is occupation parity strictly BETWEEN endpoints,
# density product uses parity of occupied support (even support count).
PC=np.array([i.bit_count()for i in range(65536)],dtype=np.int64);allw=np.arange(65536,dtype=np.int64)
assert sum(abs(v)for v in C.values())<2**48
def sg(s):return 1-2*(s%2)
def build(n):
 st=allw[PC==n];d=len(st);idx=np.full(65536,-1,np.int64);idx[st]=np.arange(d)
 D=np.zeros(d,np.int64);K=defaultdict(list)
 for (kind,h,z),v in C.items():
  if kind=='Z':D+=v*sg(PC[st&z])
  else:K[h].append((z,v))
 rr=[np.arange(d)];cc=[np.arange(d)];vv=[D]
 for (i,j),zv in K.items():
  ii=np.flatnonzero(((st>>i)^(st>>j))&1);ss=st[ii];vv0=np.zeros(len(ii),np.int64)
  for z,v in zv:vv0+=v*sg(PC[ss&z])
  middle=(1<<j)-(1<<(i+1));assert i<j
  vv0*= -sg(PC[ss&middle]);rr.append(idx[ss^((1<<i)|(1<<j))]);cc.append(ii);vv.append(vv0)
 A=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(d,d)).tocsr();A.eliminate_zeros();assert (A-A.T).nnz==0
 return A,st,idx
# Independent reflected wedge signs: x reverses occupations inside each row; y reverses row order.
def reflect(st,idx,x,y):
 p=[(3-i%4 if x else i%4)+4*(3-i//4 if y else i//4)for i in range(16)]
 new=np.zeros_like(st)
 for i,j in enumerate(p):new|=((st>>i)&1)<<j
 occ=np.array([PC[(st>>(4*r))&15]for r in range(4)]);inside=np.sum(occ*(occ-1)//2,axis=0);n=PC[st]
 inv=x*inside+y*(n*(n-1)//2-inside)
 return idx[new],sg(inv)
def block(A,st,idx):
 d=len(st);G=[reflect(st,idx,x,y)for y,x in product(range(2),repeat=2)]
 for m,s in G:
  assert np.all(m[m]==np.arange(d)) and np.all(s*s[m]==1)
  D=diags(s,dtype=np.int64);assert (D@A[m,:][:,m]@D-A).nnz==0
 assert np.array_equal(G[1][0][G[2][0]],G[3][0]) and np.array_equal(G[1][1][G[2][0]]*G[2][1],G[3][1])
 seen=np.zeros(d,bool);reps=[]
 for j in range(d):
  if seen[j]:continue
  ids={int(m[j])for m,s in G};seen[list(ids)]=True;reps.append(j)
 total=0
 for cx,cy in product([-1,1],repeat=2):
  R=[];C=[];Z=[];ln=[]
  for j in reps:
   c=Counter()
   for (m,s),chi in zip(G,[1,cx,cy,cx*cy]):c[int(m[j])]+=int(s[j])*chi
   c={k:v for k,v in c.items()if v}
   if not c:continue
   a={abs(v)for v in c.values()};assert len(a)==1
   z=a.pop();R.extend(c);C.extend([len(ln)]*len(c));Z.extend(v//z for v in c.values());ln.append(len(c))
  if ln:
   P=coo_matrix((np.array(Z,np.int64),(R,C)),shape=(d,len(ln))).tocsr();assert (P.T@P-diags(ln,dtype=np.int64)).nnz==0
   total+=len(ln);yield (cx,cy),(P.T@A@P).tocsr(),np.array(ln,np.int64)
 assert total==d
def residual(M,buffer):
 N=len(M);assert M.dtype==np.int64 and np.array_equal(M,M.T)
 scale=8192;mx=int(abs(M).max())
 while mx*scale**2>=2**51 and scale>1:scale//=2
 X=M.astype(float);X.flat[::N+1]-=buffer;Q=np.rint(np.linalg.cholesky(X)*scale);assert np.isfinite(Q).all()and np.max(abs(Q))<2**31
 Q=Q.astype(np.int64);maxq=int(np.max(abs(Q)));assert N*maxq*maxq<2**63
 rownorm=np.sum(Q*Q,axis=1,dtype=np.int64);Cauchy=int(rownorm.max());assert 0<=Cauchy<2**53
 assert mx*scale**2+Cauchy<2**62
 q=Q.astype(float);D=np.zeros_like(M);spot=[(0,0),(N-1,0),(N-1,N-1),(N//2,N//3)]
 for st in range(0,N,100):
  en=min(st+100,N);P=q[st:en]@q.T;assert np.isfinite(P).all() and np.array_equal(P,np.rint(P));P=P.astype(np.int64)
  for i,j in spot:
   if st<=i<en:assert int(P[i-st,j])==sum(int(x)*int(y)for x,y in zip(Q[i],Q[j]))
  D[st:en]=M[st:en]*scale**2-P
 assert np.array_equal(D,D.T) and int(abs(D).max())*(N+2)<2**62
 margin=int((2*np.diag(D)-np.sum(abs(D),axis=1,dtype=np.int64)).min())
 return D,margin,Cauchy
def cert(A,lens,b):
 N=len(lens);M=A.toarray();M.flat[::N+1]-=b*lens
 for buf in (1200,700,1700,2100,500,1000,1500,2000,2200):
  try:D,m,c=residual(M,buf)
  except (AssertionError,np.linalg.LinAlgError):continue
  if m>0:return m,c,1
  d=int(np.min(np.diag(D)))
  if d<=0:continue
  for b2 in (max(1,d//12),max(1,d//24),max(1,d//8),max(1,d//16),max(1,d//32),max(1,d//64)):
   try:R,m2,c2=residual(D,b2)
   except (AssertionError,np.linalg.LinAlgError):continue
   if m2>0:return m2,c2,2
 raise RuntimeError('alternate proof failed')
# PH direct complement transform on local CAR matrices. U c_i U†=eta_i c_i†;
# on occupation states sign product η_i(-1)^i=(-1)^sum_y.
phmask=sum(1<<i for i in range(16)if (i//4)%2)
B=w['B'];blocks=[];start=time.monotonic()
for n in range(9):
 A,st,idx=build(n);A2,st2,idx2=build(16-n)
 m=idx2[65535^st];s=sg(PC[st&phmask]);D=diags(s,dtype=np.int64)
 assert (D@A2[m,:][:,m]@D-A).nnz==0
 for parity,M,lens in block(A,st,idx):
  margin,Cauchy,levels=cert(M,lens,B[n]);blocks.append(dict(n=n,parity=parity,dim=len(lens),margin=margin,Cauchy=Cauchy,levels=levels))
  print('sector',n,parity,len(lens),'strict residual',margin,'levels',levels,flush=True)
assert len(blocks)==33
kfree=-F(791053391,10**9);lower=F(min(B),2*w['q']*w['Q'])+(1-F(w['alpha'],w['q']))*kfree+V/2+W/8
print('PASS',V,name,'33 sectors',str(lower),'time',time.monotonic()-start,flush=True)
Path('result_'+name).write_text(json.dumps(dict(V=str(V),W=str(W),lower=str(lower),blocks=blocks),indent=2))
