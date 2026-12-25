import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,itertools,math,json
from fractions import Fraction as F
from collections import Counter
def groupdata(side,clip=False):
 S=sorted([(x,y)for x,y in itertools.product(range(-(side//2),side//2+1),repeat=2) if not(clip and abs(x)==abs(y)==side//2)],reverse=True)
 raw=[x for x in S if x!=(0,0)];idx={p:i for i,p in enumerate(raw)}
 P=[tuple(idx[(sx*(y if sw else x),sy*(x if sw else y))]for x,y in raw)for sw,sx,sy in itertools.product((0,1),(-1,1),(-1,1))]
 assert len(set(P))==8
 E=[]
 for x,y in S:
  for v in [(x+1,y),(x,y+1)]:
   if v in S:E.append(((x,y),v))
 masks=[sum(1<<idx[p]for p in e if p!=(0,0))for e in E]
 d={p:4-sum(p in e for e in E)for p in S};assert sum(d.values())==4*len(S)-2*len(E)
 return S,raw,idx,P,E,masks,d
def orbitmap(P):
 n=len(P[0]);R=1<<n;raw=np.arange(R,dtype=np.uint32);canon=raw.copy()
 for p in P:
  # LUT permutes raw bytes as a unit, alternative to per-word bit permutation.
  tables=[]
  for k in range((n+7)//8):
   t=np.zeros(256,dtype=np.uint32)
   for j in range(256):
    t[j]=sum(((j>>i)&1)<<p[8*k+i]for i in range(min(8,n-8*k)))
   tables.append(t)
  z=np.zeros_like(raw)
  for k,t in enumerate(tables):z|=t[(raw>>(8*k))&255]
  np.minimum(canon,z,out=canon)
 reps=raw[canon==raw];rank=np.full(R,-1,dtype=np.int32);rank[reps]=np.arange(len(reps),dtype=np.int32)
 ids=rank[canon];assert ids.min()==0 and ids.max()==len(reps)-1
 mult=np.bincount(ids,minlength=len(reps)).astype(np.int64);assert set(mult)<={1,2,4,8} and mult.sum()==R
 return reps,ids,mult
class Quot:
 def __init__(self,side,clip=False):
  S,raw,idx,P,E,masks,d=groupdata(side,clip);r,ids,m=orbitmap(P)
  self.S,self.raw,self.idx,self.E,self.masks,self.d=S,raw,idx,E,masks,d
  self.r,self.ids,self.m=r,ids,m
  byte=np.array([x.bit_count()for x in range(256)],np.int64)
  self.pop=sum(byte[(r>>(8*k))&255]for k in range((len(raw)+7)//8))
  self.tr=[ids[r^np.uint32(v)]for v in masks]
  self.ztr={p:ids[r^np.uint32(0 if p==(0,0)else 1<<idx[p])]for p in S}
 def dfield(self,h,parity):
  pop=self.pop+((self.pop+parity)%2)
  return -h.numerator*(len(self.S)-2*pop)
 def mv(self,h,parity,p):
  diag=self.dfield(h,parity);D=h.denominator
  assert (int(abs(diag).max())+D*len(self.E))*int(abs(p).max())<2**63
  q=diag*p
  for t in self.tr:q-=D*p[t]
  return q
 def W(self,p):
  assert sum(self.d.values())*int(abs(p).max())<2**63
  return sum((self.d[v]*p[self.ztr[v]]for v in self.S if self.d[v]),np.zeros_like(p))
 def dot(self,a,b):return sum(int(m)*int(x)*int(y)for m,x,y in zip(self.m,a,b))
 def check_balance(self):
  # Exact dense count reciprocity for small shapes (all entries).
  R=len(self.r);N=np.zeros((R,R),np.int64)
  for t in self.tr:np.add.at(N,(np.arange(R),t),1)
  assert np.array_equal(self.m[:,None]*N,N.T*self.m[None,:])
 def small_prop(self,h,parity,minor=False):
  n=len(self.r);diag=self.dfield(h,parity);A=np.diag(diag.astype(float))
  for t in self.tr:np.add.at(A,(np.arange(n),t),-h.denominator)
  root=np.sqrt(self.m);B=A*root[:,None]/root[None,:]/h.denominator
  assert np.max(abs(B-B.T))<1e-10
  if minor:B=B[1:,1:];root=root[1:]
  v=np.linalg.eigh((B+B.T)/2)[1][:,0]/root
  p=np.rint(abs(v)*10**13).astype(np.int64);assert p.min()>0
  return p
 def verify(self,h,p,minor,odd,y):
  # Quotient arrays raw orbit amplitude, even/odd share same reps; vacuum r=0.
  n=len(self.r);D=h.denominator;assert self.r[0]==0 and p.shape==(n,)and odd.shape==(n,)and minor.shape==(n-1,)and y.shape==(n,)
  assert min(p)>0 and min(odd)>0 and min(minor)>0
  norm=self.dot(p,p);A=self.mv(h,0,p);ER=F(self.dot(p,A),D*norm)
  def r2(A,x,E,src=None):
   a,b=E.numerator,E.denominator
   if src is None:src=np.zeros_like(x)
   return F(sum(int(m)*(int(q)*b-int(v)*a*D-int(z)*D*b)**2 for m,q,v,z in zip(self.m,A,x,src)),D*D*b*b*norm)
  z=np.concatenate([[0],minor]).astype(np.int64);mu=min(F(int(x),D*int(v))for x,v in zip(self.mv(h,0,z)[1:],minor));assert mu>ER
  rr=r2(A,p,ER);EL=ER-rr/(mu-ER)
  def up(x):
   Q=10**16;z=math.isqrt(x.numerator*Q*Q//x.denominator);return F(z+(F(z*z,Q*Q)<x),Q)
  ev=2*up(rr)/(mu-ER)
  od=min(F(int(x),D*int(v))for x,v in zip(self.mv(h,1,odd),odd));gap=od-ER;assert gap>0
  # center Z maps equal raw representative.
  ry=up(r2(self.mv(h,1,y),y,ER,p))
  val=2*F(self.dot(self.W(p),y),norm);err=2*sum(self.d.values())*(2*ev/gap+(ER-EL)/(gap*gap)+ry/gap)
  return dict(n=len(self.S),h=str(h),orbits=n,Er=str(ER),El=str(EL),mu=str(mu),odd=str(od),gap=str(gap),eps=str(ev),residual=str(ry),value=str(val),q=[str(val-err),str(val+err)],float=[float(val-err),float(val+err)])
def calibration():
 G=Quot(3);G.check_balance();h=F(7,2);p=G.small_prop(h,0);m=G.small_prop(h,0,True);o=G.small_prop(h,1)
 norm=G.dot(p,p);er=F(G.dot(p,G.mv(h,0,p)),h.denominator*norm)
 R=len(p);A=np.diag(G.dfield(h,1).astype(float))
 for t in G.tr:np.add.at(A,(np.arange(R),t),-h.denominator)
 y=np.rint(np.linalg.solve(A/h.denominator-float(er)*np.eye(R),p.astype(float))).astype(np.int64)
 z=G.verify(h,p,m,o,y)
 # source previous independently audited full odd/even h3.5 q interval.
 lo,hi=map(F,z['q']);assert lo<F('0.9504127524174887') and hi>F('0.9504123501464126') and hi<1
 print('SMALL D4 FULL CALIBRATION',json.dumps(z),flush=True)
calibration()
G=Quot(5,clip=True)
assert len(G.r)==132744 and int(G.m.sum())==2**20
from scipy.sparse import coo_matrix,diags
n=len(G.r);rows=np.tile(np.arange(n,dtype=np.int32),len(G.tr));cols=np.concatenate(G.tr)
A=coo_matrix((np.ones(len(rows),dtype=np.int32),(rows,cols)),shape=(n,n)).tocsr()
assert np.all(np.asarray(A.sum(1)).ravel()==32)
M=diags(G.m.astype(np.int64),dtype=np.int64)@A
D=M-M.T;D.eliminate_zeros();assert D.nnz==0
print("21-site full D4 orbit map PASS",n,"raw",int(G.m.sum()),"edges",len(G.tr),"all directed count entries",A.nnz,"weighted reciprocity all PASS",dict(Counter(G.m)),flush=True)
