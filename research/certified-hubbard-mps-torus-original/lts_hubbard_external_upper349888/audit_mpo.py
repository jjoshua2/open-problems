"""Independent integer audit of the full torus MPO and exact small Fock tests of error radii."""
import os
for e in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[e]='1'
from fractions import Fraction as F
from itertools import product
from collections import Counter,defaultdict
import numpy as np
import run as orig

def matrices():
 I=np.eye(4,dtype=np.int64);P=np.diag([1,-1,-1,1]);D=np.diag([0,0,0,1])
 c=[]
 for sig in [0,1]:
  a=np.zeros((4,4),np.int64)
  for j in range(4):
   if j>>sig&1:a[j^(1<<sig),j]=(-1)**((j&((1<<sig)-1)).bit_count())
  c.append(a)
 Cu,Cd=c
 expected=dict(I=I,P=P,nd=D,cpuP=Cu.T@P,Pcu=P@Cu,cpdP=Cd.T@P,Pcd=P@Cd,cu=Cu,cpu=Cu.T,cd=Cd,cpd=Cd.T)
 assert set(expected)==set(orig.OPS_SPARSE)
 for name,m in expected.items():
  a=np.zeros((4,4),np.int64)
  for i,j,v in orig.OPS_SPARSE[name]:
   assert int(v)==v;a[i,j]+=int(v)
  assert np.array_equal(m,a),name
  # Every local transition is a partial signed permutation, operator norm exactly one.
  assert max(abs(a).sum(0))==max(abs(a).sum(1))==1
 return expected

def path_terms(mpo):
 states={0:Counter({():1})}
 for t in mpo:
  nxt=defaultdict(Counter)
  for l,r,op,c in t:
   assert int(c)==c
   for k,v in states.get(l,{}).items():nxt[r][k+(op,)]+=int(c)*v
  states=nxt
 assert set(states)=={0}
 return states[0]

def expected_terms(n,bonds,U):
 out=Counter()
 for i in range(n):
  if U: s=['I']*n;s[i]='nd';out[tuple(s)]+=U
 for i,j in bonds:
  for x,y in [('cpuP','cu'),('Pcu','cpu'),('cpdP','cd'),('Pcd','cpd')]:
   s=['I']*n;s[i]=x;s[j]=y
   for k in range(i+1,j):s[k]='P'
   out[tuple(s)]-=1
 return out

def check_torus():
 coords=[(x,y) for x in range(8) for y in (0,7,1,6,2,5,3,4)]
 # Independent all-pairs definition, not the original +x/+y construction.
 bonds=[];cyl=[];wrap=[]
 for i,a in enumerate(coords):
  for j,b in enumerate(coords[:i]):
   dx=min(abs(a[0]-b[0]),8-abs(a[0]-b[0]));dy=min(abs(a[1]-b[1]),8-abs(a[1]-b[1]))
   if dx+dy==1:
    bonds.append((j,i))
    if abs(a[0]-b[0])==7:wrap.append((j,i))
    else:cyl.append((j,i))
 assert len(bonds)==128 and len(cyl)==120 and len(wrap)==8
 deg=Counter(k for b in bonds for k in b);assert all(deg[i]==4 for i in range(64))
 for label,bs,U in [('torus',bonds,8),('cylinder',cyl,8),('wrap',wrap,0)]:
  actual=path_terms(orig.build_sparse_mpo(64,bs,float(U)))
  expected=expected_terms(64,bs,U);assert actual==expected
  print(label,'bonds',len(bs),'operator products',len(actual),'PASS exact JW/CAR path equality')
 return bonds

def make_mps(n,nu,nd,seed):
 rng=np.random.default_rng(seed)
 # Construct all reachable charges with finite explicit dyadic tensor entries.
 qset=[]
 for k in range(n+1):
  qset.append({(u,d) for u in range(k+1) for d in range(k+1) if 0<=nu-u<=n-k and 0<=nd-d<=n-k})
 dims=[{q:(1 if k in (0,n) else int(rng.integers(1,4))) for q in sorted(qset[k])} for k in range(n+1)]
 out=[]
 for k in range(n):
  a={}
  for q in sorted(qset[k]):
   for s,(u,d) in enumerate(orig.QN_LOC):
    r=q[0]+u,q[1]+d
    if r in qset[k+1]:
     a[q,s,r]=(rng.integers(-5,6,size=(dims[k][q],dims[k+1][r])).astype(float)/8 if seed%3==0 else rng.uniform(-0.8,0.8,size=(dims[k][q],dims[k+1][r])))
  out.append(a)
 return out

def amplitudes(mps,nu,nd):
 n=len(mps);out={}
 for s in product(range(4),repeat=n):
  if sum(j&1 for j in s)!=nu or sum((j>>1)&1 for j in s)!=nd:continue
  q=(0,0);row=[F(1)]
  for k,j in enumerate(s):
   v=orig.QN_LOC[j];r=q[0]+v[0],q[1]+v[1];A=mps[k].get((q,j,r))
   if A is None:row=[F(0)];break
   row=[sum((row[i]*F(float(A[i,l])) for i in range(len(row))),F(0)) for l in range(A.shape[1])];q=r
  assert len(row)==1;word=sum(j<<(2*k) for k,j in enumerate(s));out[word]=row[0]
 return out

def fock_pair(br,ke,bonds,U,n):
 S=sum((br[k]*v for k,v in ke.items()),F(0));H=F(0)
 for word,v in ke.items():
  H+=br[word]*v*U*sum((word>>(2*i)&3)==3 for i in range(n))
  for i,j in bonds:
   for spin in [0,1]:
    for dst,src in [(2*i+spin,2*j+spin),(2*j+spin,2*i+spin)]:
     if word>>src&1 and not word>>dst&1:
      between=(1<<max(dst,src))-(1<<(min(dst,src)+1))
      w=word^(1<<dst)^(1<<src)
      H-=(-1)**((word&between).bit_count())*br[w]*v
 return S,H

def check_small():
 n=4;bonds=[(0,1),(0,3),(1,2),(2,3)];mpo=orig.build_sparse_mpo(n,bonds,8.0)
 count=0;worst=F(0)
 for nu,nd in [(0,0),(1,2),(2,2),(4,3)]:
  for seed in range(3):
   A=make_mps(n,nu,nd,seed);B=make_mps(n,nu,nd,seed+37)
   for a,b in [(A,A),(B,B),(A,B)]:
    n1,f1=orig.precompute_mps_cert_norms(a,nu,nd);n2,f2=orig.precompute_mps_cert_norms(b,nu,nd)
    sm,sr,hm,hr=orig.certify_pair_higham(a,n1,f1,b,n2,f2,mpo,nu,nd)
    S,H=fock_pair(amplitudes(a,nu,nd),amplitudes(b,nu,nd),bonds,8,n)
    for center,radius,exact in [(sm,sr,S),(hm,hr,H)]:
     e=abs(F(center)-exact);r=F(radius);assert e<=r,(e,r,exact)
     if r:worst=max(worst,e/r)
    count+=1
 print('exact small Fock overlap/H pair tests',count,'max error/radius',float(worst),'PASS')
if __name__=='__main__':matrices();check_torus();check_small()
