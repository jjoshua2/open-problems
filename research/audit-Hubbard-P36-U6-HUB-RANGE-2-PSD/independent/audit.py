import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, json, itertools as it, hashlib, math, ctypes, time
from fractions import Fraction as F
from pathlib import Path
import relax as r
Q=2**60; n=566
def sha(x):return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def emit(file,x):
 with open(file,'a') as f:f.write(json.dumps(x,sort_keys=True)+'\n');f.flush()
d=np.load('P6x6_18_6.npz');q=json.loads(str(d['q']))
assert q['side']==[6,6] and q['density']==1 and q['U']==6 and q['only']==['h','h+'] and q['numbers'] and q['tp']==0
assert d['z'].shape==(1461336,) and d['scale'].shape==(1132,)
assert np.isfinite(d['z']).all() and np.isfinite(d['lam']).all() and np.isfinite(d['scale']).all() and (d['scale']>0).all()
assert d['rows'][0]==0 and (np.diff(d['rows'])>0).all()
stored=json.load(open('stored-floor.json')); assert stored['mu']==0 and stored['density']==1 and stored['U']==6
class Lite(r.Block):
 def entries(self):pass
# construct the only relevant two blocks, through the actual build's operator-list path, no words/Relaxation.
class Stop:
 def __init__(self,blocks,*args,**kwargs):self.blocks=blocks
r.Block=Lite;r.Relaxation=Stop
P=r.build(q)
assert [b.name for b in P.blocks]==['h','h+'] and all(b.n==n and not b.one and min(b.boxes)>=6 for b in P.blocks)
# All original source values are exact binary64, with independent ties away rounding.
def nearest(x):
 a,b=float(x).as_integer_ratio();t,s=divmod(abs(a)*Q,b);t+=2*s>=b;t*=1 if a>=0 else -1
 assert -(2**63)<t<2**63 and abs(a*Q-t*b)*2<=b
 return t
def codes(b,start,end):
 # independent slab; all I/J/r entries exactly once.
 I,J,X,Y=np.indices((end-start,n,6,6),dtype=np.int32); I=I.ravel()+start;J=J.ravel();X=X.ravel();Y=Y.ravel()
 best=np.full(len(I),np.iinfo(np.int64).max); sign=np.zeros(len(I),np.int8)
 for a,g in enumerate(b.group):
  i,j=b.to[a,I],b.to[a,J]
  dx,dy=(Y,X) if g[2] else (X,Y)
  dx=dx*g[0]+b.by[a,J,0]-b.by[a,I,0];dy=dy*g[1]+b.by[a,J,1]-b.by[a,I,1]
  for u,v in it.product((0,1),repeat=2):
   x=dx+v*b.own[j,0]-u*b.own[i,0];y=dy+v*b.own[j,1]-u*b.own[i,1]
   z=b.sg[a,I]*b.sg[a,J]*np.where(v,b.osign[j],1)*np.where(u,b.osign[i],1)
   for i0,j0,x0,y0 in ((i,j,x,y),(j,i,-x,-y)):
    c=((i0*n+j0)*64+x0%6)*64+y0%6
    old=best;sign=np.where(c<old,z,np.where((c==old)&(z!=sign),0,sign)).astype(np.int8);best=np.minimum(old,c)
 return best,sign
def validate(b):
 assert len(b.group)==8 and set(b.group)==set(r.POINT)
 for i,(k,s) in enumerate(b.ops):
  own=[]
  for x,y in it.product(range(6),repeat=2):
   z,sg=r.canonical(k,tuple(((u-x)%6,(v-y)%6) for u,v in s))
   if z==s:own.append(((x,y),sg))
  assert len(own)<=2 and own[0]==((0,0),1)
  if len(own)==2:
   assert own[1]==(tuple(b.own[i]),b.osign[i]) and all(2*x%6==0 for x in own[1][0])
  else:assert not b.own[i].any() and b.osign[i]==1
  for a,g in enumerate(b.group):
   s1,sg1=r.canonical(k,tuple((x%6,y%6) for x,y in [r.move(g,p) for p in s]))
   k2,s2=b.ops[b.to[a,i]];assert k2==k
   rr=tuple(b.by[a,i]);s3,sg3=r.canonical(k,tuple(((x+rr[0])%6,(y+rr[1])%6) for x,y in s2))
   assert s1==s3 and sg1==sg3*b.sg[a,i]
 # group closure as signed translates modulo actual own stabilizer.
 for a,g in enumerate(b.group):
  for c,h in enumerate(b.group):
   p0=r.move(g,r.move(h,(1,0)));p1=r.move(g,r.move(h,(0,1)))
   e=next(i for i,t in enumerate(b.group) if r.move(t,(1,0))==p0 and r.move(t,(0,1))==p1)
   for i in range(n):
    j=b.to[c,i];k=b.to[a,j];assert k==b.to[e,i]
    shift=(np.array(r.move(g,b.by[c,i]))+b.by[a,j]-b.by[e,i])%6
    expected=b.sg[a,j]*b.sg[c,i]*b.sg[e,i]
    assert (not shift.any() and expected==1) or (tuple(shift)==tuple(b.own[k]) and expected==b.osign[k])
def expand(b,z):
 validate(b)
 slabs=list(range(0,n,8)); names=np.empty(0,np.int64)
 for i in slabs:
  c,s=codes(b,i,min(i+8,n));names=np.union1d(names,np.unique(c))
 assert len(names)==730668
 zint=np.array([nearest(x) for x in z],dtype=np.int64)
 full=np.empty((n*n*36,),np.int64);count=np.zeros(len(names),np.int64);zero_count=np.zeros(len(names),np.int64)
 for i in slabs:
  c,s=codes(b,i,min(i+8,n));idx=np.searchsorted(names,c);assert np.array_equal(names[idx],c)
  count+=np.bincount(idx[s!=0],minlength=len(names))
  zero_count+=np.bincount(idx[s==0],minlength=len(names))
  full[i*n*36:min(i+8,n)*n*36]=zint[idx]*s
 assert np.all((count==0)|(zero_count==0)) and (count+zero_count).sum()==n*n*36
 emit('mapping.jsonl',dict(block=b.name,entries=n*n*36,names=len(names),zero_reps=int((count==0).sum()),zero_entries=int(zero_count.sum()),name_sha=sha(names),count_sha=sha(count),zero_sha=sha(zero_count),full_sha=sha(full),zint_sha=sha(zint)))
 return full
def up(x):return np.nextafter(x,np.inf)
def down(x):return np.nextafter(x,-np.inf)
def nonneg_sum(x,axis):
 assert np.isfinite(x).all() and (x>=0).all()
 # exact gamma factor rounded upper; additive term includes all possible underflow in sums.
 m=2*n+16;f=up(float(1/(1-F(m,2**53))))
 return up(up(np.sum(x,axis=axis)*f)+2.0**-900)
def upper_add(a,b):return up(a+b)
def upper_mul(a,b):return up(a*b)
root=math.isqrt(3*Q*Q);assert root*root<3*Q*Q<(root+1)**2
lo=down(float(F(root,Q)));hi=up(float(F(root+1,Q)))
lib=ctypes.CDLL(os.path.abspath('phase.so'));ptr=lambda x:x.ctypes.data_as(ctypes.c_void_p)
lib.phase.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p];lib.phase.restype=ctypes.c_int
def psd(full,block,a,b):
 R=np.empty((n,n));I=np.empty_like(R)
 assert lib.phase(ptr(full),n,a,b,ptr(R),ptr(I))==0
 # one ulp bracket for i128 -> double, scaling exact except subnormal (tiny bounded by adjacent step).
 rl=down(down(R)/(2*Q));rh=up(up(R)/(2*Q))
 il=down(down(I)/(2*Q));ih=up(up(I)/(2*Q))
 imlo=down(np.minimum.reduce([il*lo,il*hi,ih*lo,ih*hi]));imhi=up(np.maximum.reduce([il*lo,il*hi,ih*lo,ih*hi]))
 real=R/(2*Q);imag=I/(2*Q)*float(F(root,Q))
 assert np.array_equal(real,real.T) and np.array_equal(imag,-imag.T)
 M=real+1j*imag
 eri=up(np.maximum(real-rl,rh-real));eii=up(np.maximum(imag-imlo,imhi-imag))
 err=nonneg_sum(upper_add(upper_add(eri,eii),float(F(72,2*Q))),1)
 # NaN/Inf fail; d0 computed solely as proposal (not bound).
 v=float(np.linalg.eigvalsh(M)[0]);d0=max(-v,0)+2**-40
 assert math.isfinite(d0) and d0>0
 A=M.copy();A[np.diag_indices(n)]+=d0
 L=np.linalg.cholesky(A); assert np.isfinite(L).all()
 lr,li=L.real.copy(),L.imag.copy()
 RR=lr@lr.T+li@li.T;II=li@lr.T-lr@li.T
 RR-=real;II-=imag;RR[np.diag_indices(n)]-=d0
 obs=nonneg_sum(upper_add(np.abs(RR),np.abs(II)),1)
 T=upper_add(abs(lr),abs(li));row=nonneg_sum(T,1);col=nonneg_sum(T,0)
 m=8*n+64;gamma=up(float(F(m,2**53-m)))
 mag=upper_add(upper_add(upper_mul(row,np.max(col)),nonneg_sum(upper_add(abs(real),abs(imag)),1)),d0)
 arithmetic=upper_add(upper_mul(gamma,mag),2.0**-900)
 extra=upper_add(upper_add(obs,arithmetic),err); maxerr=float(extra.max())
 lift=F(d0)+F(maxerr)
 assert np.isfinite(extra).all() and maxerr>=0
 emit('momenta.jsonl',dict(block=block,k=[a,b],eigmin=v,d0=d0.hex(),row_obs=float(obs.max()).hex(),row_arith=float(arithmetic.max()).hex(),row_input=float(err.max()).hex(),maxerr=maxerr.hex(),lift=str(lift),matrix_sha=sha(M),factor_sha=sha(L),observed_R_sha=sha(RR),observed_I_sha=sha(II)))
 return lift
cache={}
def norm2(p):
 modes={m:i for i,m in enumerate(sorted({(x,y,s) for _,w in p for x,y,s,_ in w}))};assert len(modes)<=6
 dim=1<<len(modes);O=np.zeros((dim,dim),np.int64)
 for a,w in p:
  assert isinstance(a,int)
  for s in range(dim):
   b=s;sg=a
   for x,y,spin,create in reversed(w):
    bit=1<<modes[x,y,spin]
    if bool(b&bit)==bool(create):break
    sg*=(-1)**((b&(bit-1)).bit_count()%2);b^=bit
   else:O[b,s]+=sg
 G=O.T@O;key=(dim,sha(G))
 if key in cache:return cache[key]
 v=float(np.linalg.eigvalsh(G.astype(float))[-1]);u=F(math.ceil(v*2**32),2**32)+F(1,2**30)
 B=[[u*int(i==j)-int(G[i,j]) for j in range(dim)] for i in range(dim)]
 piv=[]
 for i in range(dim):
  p=B[i][i];assert p>0
  piv.append(p)
  active=[j for j in range(i+1,dim) if B[j][i]]
  for j in active:
   for k in active:
    if k>=j:
     B[j][k]-=B[j][i]*B[k][i]/p;B[k][j]=B[j][k]
 cache[key]=u
 emit('norms.jsonl',dict(matrix_sha=key[1],dim=dim,upper=str(u),min_pivot=str(min(piv))))
 return u
loss=F(0)
for z,b in enumerate(P.blocks):
 cost=sum(F(float(s))**2*norm2(p) for s,p in zip(d['scale'][z*n:(z+1)*n],b.polys))
 full=expand(b,d['z'][z*730668:(z+1)*730668]);print('mapping pass',b.name,flush=True)
 vals=[psd(full,b.name,a,c) for a,c in it.product(range(6),repeat=2)]
 add=cost*max(vals);loss+=add
 emit('block.jsonl',dict(block=b.name,cost=str(cost),max_lift=str(max(vals)),loss=str(add)))
 del full
 print('block pass',b.name,'loss',float(add),flush=True)
primary=F(stored['lost']['6x6']);secondary=F(stored['value'])-F('-0.669353')
result=dict(loss=str(loss),loss_decimal=float(loss),primary=str(primary),secondary=str(secondary),primary_pass=loss<=primary,secondary_pass=loss<=secondary,scope='conditional on author bounded identity; no new score or lower')
Path('RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
print(result,flush=True)
