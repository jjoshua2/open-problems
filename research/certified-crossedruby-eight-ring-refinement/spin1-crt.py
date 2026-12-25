from pathlib import Path
from fractions import Fraction as F
from math import isqrt,ceil
from itertools import product
import numpy as np,json,ctypes,hashlib
from scipy.linalg import eigh
from certify_tensor import matrices,sqrtup,gamma,SCALE
from prior_screen import D
assert __debug__ and ctypes.CDLL(None).fegetround()==0
assert np.finfo(np.float64).nmant==52 and np.nextafter(np.float64(0),np.float64(1))>0
assert np.float64(2**-1022)*np.float64(.5)>0
f=np.load('witness_one.npz',allow_pickle=False)
K=20;assert f['v'].shape==(729,K) and f['c'].shape==(K,)*4 and int(f['dim'])==3
G,H,Z,P=matrices(f);M=f['M'].astype(int);j=f['j'].astype(int);sg=f['sgn'].astype(int);p=int(f['parity']);assert p==1
v=f['v'].astype(np.int64);C0=f['c'].astype(np.int64)
assert np.array_equal(v[:,j],v[::-1,:]*sg[None,:])
m=sum(np.arange(729)//3**k%3 for k in range(6))-6
for a in range(K):assert np.all(v[m!=M[a],a]==0)
msum=np.zeros([K]*4,dtype=np.int64);sign=np.ones_like(msum)
for i in range(4):
 sh=[1]*4;sh[i]=K;msum+=M.reshape(sh);sign*=sg.reshape(sh)
assert np.all(C0[msum!=0]==0)and np.array_equal(C0[np.ix_(*[j]*4)],C0*sign)
R=[tuple(x)for x in f['R']];assert R==list(product(range(2),range(2)))
def graph(rings):
 idx={r:i for i,r in enumerate(rings)};out=[]
 for i,(x,y) in enumerate(rings):
  for k,(dx,dy) in enumerate(D[:3]):
   p=(x+dx,y+dy)
   if p in idx:out.append((i,idx[p],k))
 return out
internal=graph(R);assert len(internal)==5
R8=R+[(x+2,y)for x,y in R];links=graph(R8);assert len(links)==13
seam=[]
for a,b,k in links:
 if a//4==b//4:continue
 if a>=4:a,b,k=b,a,(k+3)%6
 seam.append((a,b-4,k))
assert len(seam)==3
def pairmat(k,d):
 A=(Z[k]+Z[(k+1)%6])if d==0 else(P[k]+P[(k+1)%6])
 return A.T if d==-1 else A
def shround(x,s):
 assert x.dtype==np.int64 and int(np.abs(x).max())+(1<<(s-1))<2**63
 return np.sign(x)*((np.abs(x)+(1<<(s-1)))>>s)
def qapply(X,i,O):
 A=shround(O,16)
 assert K*int(np.abs(A).max())*int(np.abs(X).max())<2**63
 Y=np.moveaxis(np.tensordot(A,X,axes=(1,i)),0,i)
 return shround(Y,24)
# deterministic integer superblock response factors; no reliance exact projected operators as inverse metric.
Aorder=sorted({(i,k)for i,j,k in seam});Border=sorted({(j,(k+3)%6)for i,j,k in seam})
def factors(order):
 out={}
 for s in(-1,0,1):
  aa=[qapply(C0,i,pairmat(k,s))for i,k in order]
  if s==0:aa=[C0]+aa
  X=np.stack(aa,axis=-1)
  assert np.all(X[msum!=s]==0)
  out[s]=X
 # exact flip covariance of factors
 assert np.array_equal(out[-1][np.ix_(*[j]*4)],out[1]*sign[...,None])
 zz=np.array([1]+[-1]*len(order));assert np.array_equal(out[0][np.ix_(*[j]*4)],out[0]*sign[...,None]*zz)
 return out
A=factors(Aorder);B=factors(Border)
# Combine all factors; local operator elements computed for this compact set, all exact dyadic inputs.
X=np.concatenate([A[s]for s in(-1,0,1)]+[B[s]for s in(-1,0,1)],axis=-1)
Q=X.reshape(-1,X.shape[-1]);n=Q.shape[0];nr=Q.shape[1]
assert int(np.abs(Q).max())**2*n<2**63
norm=sqrtup(F(int(np.sum(Q*Q,axis=0,dtype=np.int64).max()),SCALE*SCALE))
Qf=Q.astype(float)/SCALE
# common absolute bound for each bilinear cross-element; all input conversions exact.
def primes():
 p=2**24-3
 while True:
  if all(p%i for i in range(3,isqrt(p)+1,2)):yield p
  p-=2
def element(ops):
 # exact bound per element by Cauchy and spectral <= max(row l1,col l1).
 B=int(np.sum(Q*Q,axis=0,dtype=np.int64).max())
 for O in ops:B*=max(max(sum(abs(int(x))for x in y)for y in O),max(sum(abs(int(x))for x in y)for y in O.T))
 mod=1;res=np.zeros((nr,nr),dtype=object)
 for p in primes():
  assert K*(p-1)**2<2**53
  Qp=Q%p;T=Qp.reshape(X.shape).astype(float)
  for axis,O in enumerate(ops):
   mat=(O%p).astype(float);raw=np.moveaxis(np.tensordot(mat,T,axes=(1,axis)),0,axis)
   assert np.all(raw==np.rint(raw));T=(raw.astype(np.int64)%p).astype(float)
  T=T.reshape(n,nr).astype(np.int64)
  Dm=np.zeros((nr,nr),np.int64)
  chunk=4096;assert chunk*(p-1)**2<2**63
  for i in range(0,n,chunk):Dm=(Dm+(Qp[i:i+chunk].T@T[i:i+chunk])%p)%p
  m_inv=pow(mod,-1,p)
  step=((Dm.astype(object)-res)%p*m_inv)%p
  res+=mod*step;mod*=p
  if mod>2*B:break
 for a in range(nr):
  for b in range(nr):
   if res[a,b]>mod//2:res[a,b]-=mod
   assert abs(res[a,b])<=B
 print('CRT element',mod.bit_length(),'B',B.bit_length(),flush=True)
 return res,F(0)
def one(i,O):return element([O if k==i else G for k in range(4)])
def two(i,j,O,Q):return element([O if k==i else Q if k==j else G for k in range(4)])
def plus(x,y):return x[0]+y[0],x[1]+y[1]
Gram=element([G]*4);Hmat=(np.zeros((nr,nr),dtype=object),F(0))
for i in range(4):Hmat=plus(Hmat,one(i,H))
for i,j,k in internal:
 for s in(-1,0,1):Hmat=plus(Hmat,two(i,j,pairmat(k,s),pairmat((k+3)%6,-s)))
print('local matrices done',nr,float(Gram[1]),float(Hmat[1]),flush=True)
z=0;idx={}
for block,arr in [('A',A),('B',B)]:
 for s in(-1,0,1):r=arr[s].shape[-1];idx[block,s]=slice(z,z+r);z+=r
assert z==nr
def sub(M,a,b):return M[0][idx[a],idx[b]],M[1]
def kr(x,y):
 # exact rational center and elementwise error for Kronecker product of intervals
 a,ea=x;b,eb=y;c=np.kron(a,b)
 er=np.kron(abs(a),np.ones(b.shape,dtype=np.int64))*eb+np.kron(np.ones(a.shape,dtype=np.int64),abs(b))*ea+ea*eb
 return c,er
ks=[(s,-s)for s in A];dim=sum(A[s].shape[-1]*B[t].shape[-1]for s,t in ks);off={};z=0
sm=np.zeros((dim,dim),dtype=object);se=sm.copy();hm=sm.copy();he=sm.copy()
def add_at(c,e,sl,tl,pair):
 c[sl,tl]+=pair[0];e[sl,tl]+=pair[1]
for s,t in ks:
 a,b=A[s].shape[-1],B[t].shape[-1];off[s,t]=slice(z,z+a*b);z+=a*b
 sl=off[s,t];ga=sub(Gram,('A',s),('A',s));gb=sub(Gram,('B',t),('B',t))
 add_at(sm,se,sl,sl,kr(ga,gb));add_at(hm,he,sl,sl,kr(sub(Hmat,('A',s),('A',s)),gb));add_at(hm,he,sl,sl,kr(ga,sub(Hmat,('B',t),('B',t))))
for i,j,k in seam:
 for d in(-1,0,1):
  a=one(i,pairmat(k,d));b=one(j,pairmat((k+3)%6,-d))
  for s,t in ks:
   ss,tt=s+d,t-d
   if (ss,tt)not in off:continue
   add_at(hm,he,off[ss,tt],off[s,t],kr(sub(a,('A',ss),('A',s)),sub(b,('B',tt),('B',t))))
print('pair matrix done',dim,flush=True)
def propose():
 S=sm.astype(float);H=hm.astype(float);e,V=eigh((S+S.T)/2);keep=e>1e-10;T=V[:,keep]/np.sqrt(e[keep]);v,w=eigh(T.T@((H+H.T)/2)@T,subset_by_index=[0,0]);x=T@w[:,0]
 C={s:x[off[s,t]].reshape(A[s].shape[-1],B[t].shape[-1])for s,t in ks};mx=max(np.max(abs(c))for c in C.values());C={s:np.rint(c/mx*2**35).astype(np.int64)for s,c in C.items()}
 C[-1]=C[-1]+C[1];C[1]=C[-1].copy();a=np.array([1]+[-1]*len(Aorder));b=np.array([1]+[-1]*len(Border));C[0]=C[0]*(1+a[:,None]*b[None,:])
 print('PROPOSE',float(v[0]/48),flush=True)
 return {str(s):c.tolist()for s,c in C.items()}
def verify(c):
 C={int(s):np.array(v,dtype=object)for s,v in c.items()}
 assert set(C)=={-1,0,1}and np.array_equal(C[-1],C[1])
 a=np.array([1]+[-1]*len(Aorder));b=np.array([1]+[-1]*len(Border));assert np.array_equal(C[0],C[0]*a[:,None]*b[None,:])
 for s,t in ks:assert C[s].shape==(A[s].shape[-1],B[t].shape[-1])and all(type(x)==int for x in C[s].flat)
 q=np.concatenate([C[s].ravel()for s,t in ks])
 def interval(m,e):
  z=sum(q[i]*q[j]*m[i,j]for i in range(dim)for j in range(dim));er=sum(abs(q[i]*q[j])*e[i,j]for i in range(dim)for j in range(dim));return z-er,z+er
 sl,sh=interval(sm,se);hl,hh=interval(hm,he);assert sl>0
 a,b=min(F(hl,sl),F(hl,sh),F(hh,sl),F(hh,sh))/48,max(F(hl,sl),F(hl,sh),F(hh,sl),F(hh,sh))/48
 upper=F(ceil(b*10**9),10**9)
 assert upper<F(-1455386261,10**9)
 print('CERTIFIED',float(a),float(b),upper,flush=True)
 return dict(norm_lower=str(sl),norm_upper=str(sh),energy_lower=str(hl),energy_upper=str(hh),raw_lower=str(a),raw_upper=str(b),upper=str(upper))

c=json.loads("{\"0\":[[68719476736,0,0,0],[0,-126543970,-13406736732,69172820],[0,-120335604,69415044,-13406736732],[0,-13560350860,-120335604,-126543970]],\"1\":[[-128998182,-13436805728,66742056],[-120585738,64964768,-13436805728],[-13590994306,-120585738,-128998182]],\"-1\":[[-128998182,-13436805728,66742056],[-120585738,64964768,-13436805728],[-13590994306,-120585738,-128998182]]}");r=verify(c);assert F(r['upper'])<=F("-730024479/500000000");print('CRT_RESULT',json.dumps(r,separators=(',',':')),flush=True)
